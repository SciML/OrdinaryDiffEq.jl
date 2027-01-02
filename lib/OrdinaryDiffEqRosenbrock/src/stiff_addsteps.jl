function _restrict_rosenbrock32_dense!(k, cache, dt, d)
    (; dense₁, dense₂, dense_dt) = cache
    if dt == dense_dt
        k[1] = dense₁
        k[2] = dense₂
    else
        # Restrict the original quadratic to the new interval, even when the
        # right endpoint rounded or a callback has changed the state.
        α = dt / dense_dt
        scale = (one(α) - α) / (1 - 2d)
        k[1] = @.. dense₁ + (2d * scale) * (dense₁ - dense₂)
        k[2] = @.. dense₂ + scale * (dense₁ - dense₂)
    end
    return nothing
end

@inline function _rosenbrock32_rebuilt_rate(uprev, u, dt, rate)
    return iszero(dt) || muladd(dt, rate, uprev) == u ? rate : (u - uprev) / dt
end

function _ode_addsteps!(
        k, t, uprev, u, dt, f, p,
        cache::Union{
            Rosenbrock23ConstantCache,
            Rosenbrock32ConstantCache,
        },
        always_calc_begin = false, allow_calc_end = true,
        force_calc_end = false
    )
    if cache isa Rosenbrock32ConstantCache && always_calc_begin && length(k) >= 2 &&
            t == cache.dense_t && !iszero(cache.dense_dt)
        return _restrict_rosenbrock32_dense!(k, cache, dt, cache.d)
    end
    if length(k) < 2 || always_calc_begin
        if cache isa Rosenbrock32ConstantCache && iszero(dt)
            rate = f(uprev, p, t)
            copyat_or_push!(k, 1, rate)
            copyat_or_push!(k, 2, rate)
            return nothing
        end
        (; tf, uf, d) = cache
        dtγ = dt * d
        neginvdtγ = -inv(dtγ)
        dto2 = dt / 2
        tf.u = uprev

        autodiff_alg = cache.autodiff

        if autodiff_alg isa AutoFiniteDiff
            autodiff_alg = SciMLBase.@set autodiff_alg.dir = sign(dt)
        end

        dT = DI.derivative(tf, autodiff_alg, t)

        mass_matrix = f.mass_matrix
        if uprev isa Number
            J = DI.derivative(uf, autodiff_alg, uprev)
            W = neginvdtγ .+ J
        else
            J = DI.jacobian(uf, autodiff_alg, uprev)
            if mass_matrix isa UniformScaling
                W = neginvdtγ * mass_matrix + J
            else
                W = @.. neginvdtγ * mass_matrix .+ J
            end
        end
        f₀ = f(uprev, p, t)
        k₁ = _restructure_state(uprev, W \ _vec((f₀ + dtγ * dT))) * neginvdtγ
        tmp = @.. uprev + dto2 * k₁
        f₁ = f(tmp, p, t + dto2)
        if mass_matrix === I
            k₂ = _restructure_state(uprev, W \ _vec(f₁ - k₁))
        else
            k₂ = _restructure_state(uprev, W \ _vec(f₁ - mass_matrix * k₁))
        end
        k₂ = @.. k₂ * neginvdtγ + k₁
        if cache isa Rosenbrock32ConstantCache
            rate = @.. _rosenbrock32_rebuilt_rate(uprev, u, dt, k₂)
            k₁ = @.. k₁ + 2d * (rate - k₂)
            k₂ = rate
        end
        copyat_or_push!(k, 1, k₁)
        copyat_or_push!(k, 2, k₂)
    end
    return nothing
end

function _ode_addsteps!(
        k, t, uprev, u, dt, f, p, cache::Rosenbrock32Cache,
        always_calc_begin = false, allow_calc_end = true, force_calc_end = false
    )
    if always_calc_begin && length(k) >= 2 && t == cache.dense_t && !iszero(cache.dense_dt)
        return _restrict_rosenbrock32_dense!(k, cache, dt, cache.tab.d)
    end
    if length(k) < 2 || always_calc_begin
        (; du1, du2, tab) = cache
        f(du1, uprev, p, t)
        f(du2, u, p, t + dt)
        @.. du1 = du1 + 2 * tab.d * (_rosenbrock32_rebuilt_rate(uprev, u, dt, du2) - du2)
        @.. du2 = _rosenbrock32_rebuilt_rate(uprev, u, dt, du2)
        copyat_or_push!(k, 1, du1)
        copyat_or_push!(k, 2, du2)
    end
    return nothing
end

function _ode_addsteps!(
        k, t, uprev, u, dt, f, p, cache::RosenbrockCombinedConstantCache,
        always_calc_begin = false, allow_calc_end = true,
        force_calc_end = false
    )
    if length(k) < size(cache.tab.H, 1) || always_calc_begin
        (; tf, uf) = cache
        (; A, C, gamma, c, d, H) = cache.tab

        invdt = inv(dt)
        dtgamma = dt * gamma
        mass_matrix = f.mass_matrix

        # Time derivative
        tf.u = uprev

        autodiff_alg = cache.autodiff

        if autodiff_alg isa AutoFiniteDiff
            autodiff_alg = SciMLBase.@set autodiff_alg.dir = sign(dt)
        end

        dT = DI.derivative(tf, autodiff_alg, t)

        # Jacobian
        uf.t = t
        if uprev isa AbstractArray
            J = DI.jacobian(uf, autodiff_alg, uprev)
            W = mass_matrix / dtgamma - J
        else
            J = DI.derivative(uf, autodiff_alg, uprev)
            W = 1 / dtgamma - J
        end

        num_stages = size(A, 1)
        du = f(uprev, p, t)
        linsolve_tmp = @.. du + (dt * d[1]) * dT
        k1 = _restructure_state(uprev, W \ _vec(linsolve_tmp))
        # constant number for type stability make sure this is greater than num_stages
        ks = ntuple(Returns(k1), Val(20))
        # Last stage affect's ks for Rodas5,5P,6P
        for stage in 2:num_stages
            u_stage = uprev
            for i in 1:(stage - 1)
                u_stage = @.. u_stage + A[stage, i] * ks[i]
            end

            du = f(u_stage, p, t + c[stage] * dt)

            # Compute linsolve_tmp for current stage
            linsolve_tmp = zero(du)
            if mass_matrix === I
                for i in 1:(stage - 1)
                    linsolve_tmp = @.. linsolve_tmp + (C[stage, i] * invdt) * ks[i]
                end
            else
                for i in 1:(stage - 1)
                    linsolve_tmp = @.. linsolve_tmp + (C[stage, i] * invdt) * ks[i]
                end
                linsolve_tmp = mass_matrix * linsolve_tmp
            end
            linsolve_tmp = @.. du + (dt * d[stage]) * dT + linsolve_tmp
            ks = Base.setindex(ks, _restructure_state(uprev, W \ _vec(linsolve_tmp)), stage)
        end

        if size(H, 1) > 0
            for j in 1:size(H, 1)
                kj = zero(ks[1])
                # Last stage affect's ks for Rodas5,5P,6P
                for i in 1:num_stages
                    kj = @.. kj + H[j, i] * ks[i]
                end
                copyat_or_push!(k, j, kj)
            end
        else
            # Methods with empty H (Rodas3, ROS34PW3, etc.) have no stiff-aware
            # dense output coefficients. Store f₀ and f₁ for standard Hermite
            # interpolation (same as the generic _ode_addsteps! fallback).
            copyat_or_push!(k, 1, f(uprev, p, t))
            copyat_or_push!(k, 2, f(u, p, t + dt))
        end
    end
    return nothing
end

function _ode_addsteps!(
        k, t, uprev, u, dt, f, p, cache::RosenbrockCache,
        always_calc_begin = false, allow_calc_end = true,
        force_calc_end = false
    )
    if length(k) < 2 || always_calc_begin
        (;
            du, du1, du2, tmp, ks, dT, J, W, uf, tf,
            linsolve_tmp, jac_config, fsalfirst, weight,
        ) = cache
        (; A, C, gamma, c, d, H) = cache.tab

        # Assignments
        sizeu = size(u)
        uidx = eachindex(uprev)
        mass_matrix = f.mass_matrix
        tmp = ks[end]

        # Precalculations
        dtC = C .* inv(dt)
        dtd = dt .* d
        dtgamma = dt * gamma

        @.. linsolve_tmp = @muladd fsalfirst + dtgamma * dT

        # Jacobian does not need to be re-evaluated after an event since it's unchanged
        jacobian2W!(W, mass_matrix, dtgamma, J)

        linsolve = cache.linsolve

        linres = dolinsolve(
            cache, linsolve; alg = cache.alg, A = W, b = _vec(linsolve_tmp), cache.reltol
        )
        @.. $(_vec(ks[1])) = -linres.u
        # Last stage affect's ks for Rodas5,5P,6P
        for stage in 2:length(ks)
            tmp .= uprev
            for i in 1:(stage - 1)
                @.. tmp += A[stage, i] * _vec(ks[i])
            end
            f(du, tmp, p, t + c[stage] * dt)

            if mass_matrix === I
                @.. linsolve_tmp = du + dtd[stage] * dT
                for i in 1:(stage - 1)
                    @.. linsolve_tmp += dtC[stage, i] * _vec(ks[i])
                end
            else
                fill!(du1, zero(eltype(du1)))
                for i in 1:(stage - 1)
                    @.. du1 += dtC[stage, i] * _vec(ks[i])
                end
                mul!(_vec(du2), mass_matrix, _vec(du1))
                @.. linsolve_tmp = du + dtd[stage] * dT + du2
            end

            linres = dolinsolve(
                cache, linsolve; alg = cache.alg, b = _vec(linsolve_tmp), cache.reltol
            )
            @.. $(_vec(ks[stage])) = -linres.u
        end

        if size(H, 1) > 0
            for j in 1:size(H, 1)
                copyat_or_push!(k, j, zero(du))
                # Last stage affect's ks for Rodas5,5P,6P
                for i in 1:length(ks)
                    @.. k[j] += H[j, i] * _vec(ks[i])
                end
            end
        else
            # Methods with empty H (Rodas3, ROS34PW3, etc.) have no stiff-aware
            # dense output coefficients. Store f₀ and f₁ for standard Hermite
            # interpolation (same as the generic _ode_addsteps! fallback).
            rtmp = similar(u, eltype(eltype(k)))
            f(rtmp, uprev, p, t)
            copyat_or_push!(k, 1, rtmp)
            f(rtmp, u, p, t + dt)
            copyat_or_push!(k, 2, rtmp)
        end
    end
    return nothing
end

# Tsit5DA: explicit RK stages for addsteps (pure ODE only, ignores algebraic coupling)
function _ode_addsteps!(
        k, t, uprev, u, dt, f, p, cache::HybridExplicitImplicitConstantCache,
        always_calc_begin = false, allow_calc_end = true,
        force_calc_end = false
    )
    if length(k) < size(cache.tab.H, 1) || always_calc_begin
        (; tf, uf) = cache
        (; A, C, gamma, b, c, d, H) = cache.tab

        num_stages = size(A, 1)

        # Compute explicit RK stages
        du = f(uprev, p, t)
        ks1 = dt .* du
        ks = ntuple(Returns(ks1), Val(12))
        for stage in 2:num_stages
            u_stage = uprev
            for i in 1:(stage - 1)
                u_stage = @.. u_stage + A[stage, i] * ks[i]
            end
            du = f(u_stage, p, t + c[stage] * dt)
            ks = Base.setindex(ks, dt .* du, stage)
        end

        # Dense output
        for j in 1:size(H, 1)
            kj = zero(ks[1])
            for i in 1:num_stages
                kj = @.. kj + H[j, i] * ks[i]
            end
            copyat_or_push!(k, j, kj)
        end
    end
    return nothing
end

function _ode_addsteps!(
        k, t, uprev, u, dt, f, p, cache::HybridExplicitImplicitCache,
        always_calc_begin = false, allow_calc_end = true,
        force_calc_end = false
    )
    if length(k) < size(cache.tab.H, 1) || always_calc_begin
        (; du, du1, du2, tmp, ks, dT, J, W, uf, tf, linsolve_tmp, jac_config, fsalfirst, weight) = cache
        (; A, C, gamma, b, c, d, H) = cache.tab

        num_stages = size(A, 1)
        mass_matrix = f.mass_matrix

        # Compute explicit RK stages
        f(fsalfirst, uprev, p, t)
        @.. ks[1] = dt * fsalfirst

        for stage in 2:num_stages
            tmp .= uprev
            for i in 1:(stage - 1)
                @.. tmp += A[stage, i] * ks[i]
            end
            f(du, tmp, p, t + c[stage] * dt)
            @.. ks[stage] = dt * du
        end

        # Dense output
        for j in 1:size(H, 1)
            copyat_or_push!(k, j, zero(du))
            for i in 1:num_stages
                @.. k[j] += H[j, i] * _vec(ks[i])
            end
        end
    end
    return nothing
end
