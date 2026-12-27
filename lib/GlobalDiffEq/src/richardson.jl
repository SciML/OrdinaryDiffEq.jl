"""
    GlobalRichardson(alg)

Wrap an ODE algorithm with global Richardson extrapolation.
"""
struct GlobalRichardson{A <: SciMLBase.AbstractODEAlgorithm} <: GlobalDiffEqAlgorithm
    alg::A
end

# Forward algorithm traits to the wrapped algorithm
# This allows GlobalRichardson to inherit capabilities from the inner algorithm
SciMLBase.allows_arbitrary_number_types(alg::GlobalRichardson) =
    SciMLBase.allows_arbitrary_number_types(alg.alg)
SciMLBase.allowscomplex(alg::GlobalRichardson) =
    SciMLBase.allowscomplex(alg.alg)
SciMLBase.isautodifferentiable(alg::GlobalRichardson) =
    SciMLBase.isautodifferentiable(alg.alg)
SciMLBase.forwarddiffs_model(alg::GlobalRichardson) =
    SciMLBase.forwarddiffs_model(alg.alg)
SciMLBase.forwarddiffs_model_time(alg::GlobalRichardson) =
    SciMLBase.forwarddiffs_model_time(alg.alg)
SciMLBase.forwarddiff_chunksize(alg::GlobalRichardson) =
    SciMLBase.forwarddiff_chunksize(alg.alg)

function SciMLBase.__solve(
        prob::Union{SciMLBase.AbstractODEProblem, SciMLBase.AbstractDAEProblem},
        alg::GlobalRichardson, args...;
        dt, kwargs...
    )
    opt = Dict(kwargs)
    otheropts = delete!(copy(opt), :dt)
    tstops = get(opt, :tstops, range(prob.tspan[1], stop = prob.tspan[2], step = dt))
    local sol
    val,
        err = Richardson.extrapolate(
        dt, rtol = get(opt, :reltol, 1.0e-3),
        atol = get(opt, :abstol, 1.0e-6), contract = 0.5
    ) do _dt
        # The outer solve has already merged the callback of the problem into `kwargs`.
        # `merge_callbacks = false` lets that callback replace the one in `prob.kwargs`,
        # so each affect acts once and `sol.prob` keeps its callback. It comes after
        # `otheropts`, so a `merge_callbacks = true` in `prob.kwargs` does not override it.
        sol = solve(
            prob, alg.alg, args...; dt = _dt, adaptive = false,
            otheropts..., merge_callbacks = false
        )
        # Convert Vector{Vector{T}} to Matrix{T} for Richardson.jl compatibility
        reduce(hcat, sol.(tstops))
    end
    return sol
end
