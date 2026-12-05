column_chunk(::Val{0}, n) = ForwardDiff.Chunk(n)
column_chunk(::Val{N}, n) where {N} = ForwardDiff.Chunk{min(N, n)}()

column_time_rhs!(du, t, f, u, p) = f(du, u, p, BatchTime(t))

function prepare_column_jacobian(f, du, ad, u, p, t, ::ForwardDiff.Chunk{N}) where {N}
    seeds = ntuple(_ -> fill!(similar(u), zero(eltype(u))), Val(N))
    prep = DI.prepare_pushforward(f, du, ad, u, seeds, DI.Constant(p), DI.Constant(t))
    return (; prep, seeds)
end

function prepare_column_derivatives(alg, f, p, u, t, du)
    has_jac, has_tgrad = SciMLBase.has_jac(f), SciMLBase.has_tgrad(f)
    ad = alg_autodiff(alg)
    if !(has_jac && has_tgrad) && !(ad isa AutoForwardDiff)
        throw(ArgumentError("Vector-time Rosenbrock derivatives require AutoForwardDiff or analytic jac and tgrad callbacks."))
    end
    jacobian = if !has_jac
        chunk = column_chunk(OrdinaryDiffEqCore.get_chunksize(alg), size(u, 1))
        prepare_column_jacobian(f, du, ad, u, p, t, chunk)
    end
    tgradient = if !has_tgrad
        seeds = (fill!(similar(t.values), one(eltype(t.values))),)
        prep = DI.prepare_pushforward(
            column_time_rhs!, du, ad, t.values, seeds, DI.Constant(f), DI.Constant(u), DI.Constant(p)
        )
        (; prep, seeds)
    end
    return (; ad, jacobian, tgradient)
end

function column_jacobian!(J, integrator, du, derivatives)
    (; f, uprev, p, t) = integrator
    (; ad, jacobian) = derivatives
    if jacobian === nothing
        fill!(J, zero(eltype(J)))
        f.jac(J, uprev, p, t)
    else
        (; prep, seeds) = jacobian
        n = size(uprev, 1)
        width = length(seeds)
        # Independence lets a single direction seed the same row of every column.
        for first in 1:width:n
            offset = min(first, n - width + 1) - 1
            for i in eachindex(seeds)
                seeds[i] .= axes(uprev, 1) .== offset + i
            end
            blocks = ntuple(i -> selectdim(J, 2, offset + i), width)
            DI.pushforward!(f, du, blocks, prep, ad, uprev, seeds, DI.Constant(p), DI.Constant(t))
            OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
        end
    end
    integrator.stats.njacs += 1
    return nothing
end

function column_tgradient!(dT, integrator, du, derivatives)
    (; f, uprev, p, t) = integrator
    (; ad, tgradient) = derivatives
    if tgradient === nothing
        fill!(dT, zero(eltype(dT)))
        f.tgrad(dT, uprev, p, t)
    else
        (; prep, seeds) = tgradient
        DI.pushforward!(
            column_time_rhs!, du, (dT,), prep, ad, t.values, seeds,
            DI.Constant(f), DI.Constant(uprev), DI.Constant(p)
        )
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    end
    return nothing
end
