using OrdinaryDiffEqBDF, OrdinaryDiffEqCore, SciMLBase, Test
using LinearAlgebra: Diagonal, I

@testset "BDF history after a discontinuity" begin
    for (name, alg) in ("QNDF" => QNDF(), "QNDF2" => QNDF2(), "QBDF" => QBDF(), "QBDF2" => QBDF2()),
            inplace in (false, true),
            direction in (1.0, -1.0), adaptive in (false, true), modification in (:state, :rewind)
        @testset "$name inplace=$inplace direction=$direction adaptive=$adaptive modification=$modification" begin
            f = inplace ? ((du, u, p, t) -> (du .= p[1] .* u .+ p[2])) :
                ((u, p, t) -> p[1] .* u .+ p[2])
            prob = ODEProblem(f, [1.0], (0.0, 3direction), [1.0, 0.0])
            integrator = init(prob, alg; dt = direction / 8, dtmax = 1 / 8, adaptive, save_everystep = false, abstol = 1.0e-10, reltol = 1.0e-10)
            while direction * integrator.t < 1
                step!(integrator)
            end
            if modification == :rewind
                change_t_via_interpolation!(integrator, (integrator.tprev + integrator.t) / 2)
            end
            event_time = integrator.t
            slope = startswith(name, "QBDF") ? 1.0 : 0.0
            integrator.u .= 4
            integrator.p .= (0, slope)
            derivative_discontinuity!(integrator, true)
            for _ in 1:8
                step!(integrator)
                @test integrator.u ≈ [4 + slope * (integrator.t - event_time)]
            end
        end
    end
end

# No-event QNDF2 with a user dt that triggers an early rejection must keep the
# attempt-based startup counter (`cnt` counts attempts since the last history
# reset; the first two use BDF1 coefficients).
@testset "QNDF2 no-event early rejection step count" begin
    function rober!(du, u, p, t)
        y₁, y₂, y₃ = u
        k₁, k₂, k₃ = p
        du[1] = -k₁ * y₁ + k₃ * y₂ * y₃
        du[2] = k₁ * y₁ - k₂ * y₂^2 - k₃ * y₂ * y₃
        du[3] = k₂ * y₂^2
        return nothing
    end
    prob = ODEProblem(rober!, [1.0, 0.0, 0.0], (0.0, 1.0e3), (0.04, 3.0e7, 1.0e4))
    sol = solve(prob, QNDF2(); dt = 1.0e-3, abstol = 1.0e-4, reltol = 1.0e-4)
    @test sol.retcode == ReturnCode.Success
    @test sol.stats.naccept == 54
    @test sol.stats.nreject == 1
end

# `reinit!` must not leave QNDF2 event anchors stale relative to reset `iter`.
@testset "QNDF2 reinit! preserves Success on Robertson" begin
    function rober!(du, u, p, t)
        y₁, y₂, y₃ = u
        k₁, k₂, k₃ = p
        du[1] = -k₁ * y₁ + k₃ * y₂ * y₃
        du[2] = k₁ * y₁ - k₂ * y₂^2 - k₃ * y₂ * y₃
        du[3] = k₂ * y₂^2
        return nothing
    end
    prob = ODEProblem(rober!, [1.0, 0.0, 0.0], (0.0, 1.0e3), (0.04, 3.0e7, 1.0e4))
    integ = init(prob, QNDF2(); dt = 1.0e-3, abstol = 1.0e-4, reltol = 1.0e-4)
    solve!(integ)
    @test integ.sol.retcode == ReturnCode.Success
    reinit!(integ)
    solve!(integ)
    @test integ.sol.retcode == ReturnCode.Success
end

# After a mid-solve event, `reinit!(; reinit_cache=false)` zeroes `iter` without
# calling `initialize!`, so `perform_step!` must re-anchor when
# `iter <= iter_at_event`. Stats are not reset by `reinit!`, so a correct
# re-solve doubles the first run's accept/reject counts (without the branch:
# Robertson QNDF2 goes ~130/5 → ~400/124).
@testset "QNDF2 reinit!(; reinit_cache=false) re-anchors after an event" begin
    function rober!(du, u, p, t)
        y₁, y₂, y₃ = u
        du[1] = -0.04y₁ + 1.0e4 * y₂ * y₃
        du[2] = 0.04y₁ - 3.0e7 * y₂^2 - 1.0e4 * y₂ * y₃
        du[3] = 3.0e7 * y₂^2
        return nothing
    end
    prob = ODEProblem(rober!, [1.0, 0.0, 0.0], (0.0, 100.0))
    tev = 50.0
    cb = DiscreteCallback((u, t, integrator) -> t == tev, integrator -> (integrator.u .*= 1.0))
    integ = init(prob, QNDF2(); callback = cb, tstops = [tev], abstol = 1.0e-6, reltol = 1.0e-6)
    solve!(integ)
    @test integ.sol.retcode == ReturnCode.Success
    first_naccept = integ.stats.naccept
    first_nreject = integ.stats.nreject
    reinit!(integ; reinit_cache = false)
    solve!(integ)
    @test integ.sol.retcode == ReturnCode.Success
    @test integ.stats.naccept == 2 * first_naccept
    @test integ.stats.nreject == 2 * first_nreject
end

# QNDF2/QBDF2 start with two BDF1 steps. After the first accepted step, `D[1]`
# is the first difference at `dtₙ₋₁`. A change of `dt` on the second step must
# rescale that difference; otherwise `commit_step!` stores a wrong `D[2]` and
# the first QNDF2 step leaves the linear solution `u' = 1`.
@testset "QNDF2 rescales D on a second-step dt change" begin
    for (name, alg) in ("QNDF2" => QNDF2(), "QBDF2" => QBDF2()),
            inplace in (false, true), direction in (1.0, -1.0)
        @testset "$name inplace=$inplace direction=$direction" begin
            f = inplace ? ((du, u, p, t) -> (du .= 1; nothing)) :
                ((u, p, t) -> [1.0])
            prob = ODEProblem(f, [0.0], (0.0, direction))
            integ = init(
                prob, alg; dt = direction * 0.1, adaptive = false,
                save_everystep = false
            )
            step!(integ)
            @test integ.u[1] ≈ integ.t
            set_proposed_dt!(integ, direction * 0.2)
            step!(integ)
            @test integ.u[1] ≈ integ.t
            step!(integ)
            @test integ.t ≈ direction * 0.5
            @test integ.u[1] ≈ integ.t

            # Implicit Euler is the BDF1 startup map for `u' = -u`. The second
            # difference after a `dt` change is formed from the rescaled first
            # difference, independently of the solver cache.
            dt1 = direction * 0.1
            dt2 = direction * 0.2
            u1 = 1 / (1 + dt1)
            u2 = u1 / (1 + dt2)
            d2 = (u2 - u1) - (u1 - 1) * (dt2 / dt1)
            f2 = inplace ? ((du, u, p, t) -> (du .= -u; nothing)) :
                ((u, p, t) -> -u)
            u0 = inplace ? [1.0] : 1.0
            integ2 = init(
                ODEProblem(f2, u0, (0.0, direction)), alg;
                dt = dt1, adaptive = false, save_everystep = false
            )
            step!(integ2)
            set_proposed_dt!(integ2, dt2)
            step!(integ2)
            @test first(integ2.u) ≈ u2
            @test first(integ2.cache.D[2]) ≈ d2
        end
    end
end

@testset "QNDF2 startup rescaling" begin
    @testset "Positive-domain BDF1 predictor" begin
        decay(u) = -u - 0.01sqrt(u)
        implicit_euler(u, dt) = ((sqrt((0.01dt)^2 + 4(1 + dt) * u) - 0.01dt) / (2(1 + dt)))^2
        dt1, dt2 = 0.125, 1.25
        u1 = implicit_euler(1.0, dt1)
        u2 = implicit_euler(u1, dt2)
        for (name, alg) in ("QNDF2" => QNDF2(), "QBDF2" => QBDF2()), inplace in (false, true),
                (mass_matrix, scale) in ((I, 1.0), (Diagonal([2.0]), 2.0))
            @testset "$name inplace=$inplace scale=$scale" begin
                f = inplace ? ((du, u, p, t) -> (du[1] = p * decay(u[1]); nothing)) :
                    ((u, p, t) -> [p * decay(u[1])])
                prob = ODEProblem(ODEFunction(f; mass_matrix), [1.0], (0.0, dt1 + dt2), scale)
                sol = solve(prob, alg; dt = dt2, tstops = [dt1], adaptive = false, abstol = 1.0e-8, reltol = 1.0e-8)
                @test sol.retcode == ReturnCode.Success
                @test sol.t[end] == dt1 + dt2
                @test only(sol.u[end]) ≈ u2
            end
        end
    end

    @testset "Float32 BDF1 forcing term" begin
        h = 2.0f0^-24
        function plateau_rate(t)
            x = clamp((t - h) / h, 0.0f0, 1.0f0)
            return (1 - 18x^2 + 32x^3 - 15x^4) / h
        end
        for alg in (QNDF2(), QBDF2()), inplace in (false, true)
            f = inplace ? ((du, u, p, t) -> (du[1] = plateau_rate(t); nothing)) :
                ((u, p, t) -> [plateau_rate(t)])
            prob = ODEProblem(f, [0.25f0], (0.0f0, h + 0.5f0))
            sol = solve(prob, alg; dt = 0.5f0, tstops = [h], adaptive = false)
            @test sol.retcode == ReturnCode.Success
            @test sol.t[end] == h + 0.5f0
            @test only(sol.u[end]) == 1.25f0
        end
    end

    @testset "Cache reuse with a changed first step" begin
        rate(t) = 1.0f6 * max(0.0f0, 1.0f0 - 1.0f6 * t)^2
        for alg in (QNDF2(), QBDF2()), inplace in (false, true)
            f = inplace ? ((du, u, p, t) -> (du[1] = rate(t); nothing)) :
                ((u, p, t) -> [rate(t)])
            integ = init(
                ODEProblem(f, [1.0f0], (0.0f0, 1.0f0)), alg;
                dt = 1.0f-7, adaptive = false, abstol = 1.0f-7, reltol = 1.0f-6
            )
            for _ in 1:6
                step!(integ)
            end
            plateau = 1.234567f0
            reinit!(integ, [plateau]; t0 = 0.01f0, reinit_cache = false)
            set_proposed_dt!(integ, 1.0f-4)
            step!(integ)
            @test integ.t == 0.0101f0
            @test SciMLBase.successful_retcode(integ.sol)
            @test abs(only(integ.u) - plateau) <= 4eps(plateau)
        end
    end

    @testset "Large second-step ratio with Float16 time" begin
        for alg in (QNDF2(), QBDF2()), inplace in (false, true)
            f = inplace ? ((du, u, p, t) -> (du[1] = 1.0; nothing)) :
                ((u, p, t) -> [1.0])
            dt1 = Float16(1 / 1024)
            dt2 = Float16(1 / 4)
            integ = init(
                ODEProblem(f, [0.0], (Float16(0), Float16(1))), alg;
                dt = dt1, adaptive = false
            )
            step!(integ)
            set_proposed_dt!(integ, dt2)
            step!(integ)
            @test SciMLBase.successful_retcode(integ.sol)
            @test integ.t == dt1 + dt2
            @test only(integ.u) == dt1 + dt2
            @test iszero(only(integ.cache.D[2]))
            step!(integ)
            @test integ.t == dt1 + 2dt2
            # The order-two coefficients are evaluated in the precision of the time type.
            @test Float16(only(integ.u)) == dt1 + 2dt2

            first_tstop = floatmin(Float16)
            tf = Float16(4)
            integ = init(
                ODEProblem(f, [0.0], (Float16(0), tf)), alg;
                dt = tf, tstops = [first_tstop], adaptive = false
            )
            solve!(integ)
            @test integ.sol.retcode == ReturnCode.Success
            @test integ.t == tf
            @test Float16(only(integ.u)) == tf
            @test iszero(only(integ.cache.D[2]))
        end
    end
end

function qndf_one_attempt!(integ)
    OrdinaryDiffEqCore.loopheader!(integ)
    OrdinaryDiffEqCore.perform_step!(integ, integ.cache)
    OrdinaryDiffEqCore._loopfooter!(integ)
    return integ
end

# After a discontinuity the restart must write `cache.order`, `cache.prevorder`
# and `cache.dtprev`. Otherwise a rejected first post-event attempt restores the
# pre-event order on the retry, and an accepted restart leaves the old order in
# the accept controller.
@testset "QNDF persists order and dtprev across restart attempts" begin
    for (name, alg) in ("QNDF" => QNDF(), "QBDF" => QBDF()),
            inplace in (false, true)
        @testset "$name inplace=$inplace accepted restart" begin
            f = inplace ? ((du, u, p, t) -> (du .= p[1] .* u .+ p[2]; nothing)) :
                ((u, p, t) -> p[1] .* u .+ p[2])
            prob = ODEProblem(f, [1.0], (0.0, 3.0), [1.0, 0.0])
            integ = init(
                prob, alg; dt = 1 / 8, dtmax = 1 / 8, adaptive = true,
                save_everystep = false, abstol = 1.0e-10, reltol = 1.0e-10
            )
            while integ.t < 1
                step!(integ)
            end
            @test integ.cache.order > 2
            integ.u .= 4
            integ.p .= (0.0, 0.0)
            derivative_discontinuity!(integ, true)
            step!(integ)
            @test integ.u[1] ≈ 4
            @test integ.cache.order <= 2
        end

        @testset "$name inplace=$inplace rejected restart" begin
            f = inplace ? ((du, u, p, t) -> (du .= p .* u; nothing)) :
                ((u, p, t) -> p .* u)
            prob = ODEProblem(f, [1.0], (0.0, 10.0), -0.1)
            integ = init(
                prob, alg; dt = 0.05, adaptive = true, save_everystep = false,
                abstol = 1.0e-10, reltol = 1.0e-10
            )
            while integ.t < 1
                step!(integ)
            end
            @test integ.cache.order > 1
            integ.p = -1000.0
            derivative_discontinuity!(integ, true)
            qndf_one_attempt!(integ)
            @test !integ.accept_step
            @test integ.cache.order == 1
            @test integ.cache.prevorder == 1
            @test integ.cache.dtprev == one(integ.dt)
        end
    end
end
