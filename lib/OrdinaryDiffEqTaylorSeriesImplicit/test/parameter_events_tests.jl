using OrdinaryDiffEqTaylorSeriesImplicit: TaylorRadauLA5
using SciMLBase

mutable struct TaylorMutableRate
    value::Float64
end

@testset "Parameters without shared value snapshots" begin
    for (p, rate, set_rate!) in (
            (TaylorMutableRate(-1.0), p -> p.value, (p, x) -> (p.value = x)),
            (Ref(-1.0), p -> p[], (p, x) -> (p[] = x)),
            ((; config = TaylorMutableRate(-1.0)), p -> p.config.value, (p, x) -> (p.config.value = x)),
        )
        rhs! = (du, u, p, t) -> (du[1] = rate(p) * u[1]; nothing)
        prob = ODEProblem(rhs!, [1.0], (0.0, 0.15), p)
        alg = TaylorRadauLA5()
        opts = (; dtmax = 0.01, reltol = 1.0e-8, abstol = 1.0e-11)
        for k in (-1.0, -2.0)
            set_rate!(p, k)
            sol = solve(prob, alg; opts...)
            @test SciMLBase.successful_retcode(sol)
            @test only(sol.u[end]) ≈ exp(0.15k) atol = 1.0e-8 rtol = 0
        end
        set_rate!(p, -1.0)
        cb = DiscreteCallback(
            (u, t, it) -> t == 0.06,
            it -> (set_rate!(it.p, -2.0); SciMLBase.derivative_discontinuity!(it, true))
        )
        sol = solve(prob, alg; opts..., callback = cb, tstops = [0.06])
        @test SciMLBase.successful_retcode(sol)
        @test only(sol.u[end]) ≈ exp(-0.24) atol = 1.0e-8 rtol = 0

        it = init(prob, alg; opts...)
        SciMLBase.solve!(it)
        set_rate!(it.p, -3.0)
        SciMLBase.reinit!(it, [1.0])
        SciMLBase.solve!(it)
        @test SciMLBase.successful_retcode(it.sol)
        @test only(it.u) ≈ exp(-0.45) atol = 1.0e-8 rtol = 0
    end
end

@testset "TaylorRadauLA5 parameter discontinuities" begin
    function quadratic_parameter!(du, u, p, t)
        du[1] = p[1] * u[1]^2 + t * u[1]
        return nothing
    end
    function quadratic_exact(t, terms = 36)
        return setprecision(BigFloat, 256) do
            b = BigFloat(t)
            s = min(b, BigFloat(0.06))
            integral(x) = sum(x^(2k + 1) / (big(2)^k * factorial(big(k)) * (2k + 1)) for k in 0:terms)
            return Float64(exp(b^2 / 2) / (1 + integral(s) + BigFloat(1.3) * (integral(b) - integral(s))))
        end
    end

    @testset "Default solver and analytic quadratic solution" begin
        @test quadratic_exact(0.15) ≈ 0.8587024189772459 atol = 1.0e-15 rtol = 0
        @test quadratic_exact(0.15) == quadratic_exact(0.15, 45)
        errors = Float64[]
        for reltol in (1.0e-6, 1.0e-9)
            events = Ref(0)
            affect! = function (it)
                events[] += 1
                it.p[1] = -1.3
                return SciMLBase.derivative_discontinuity!(it, true)
            end
            cb = DiscreteCallback((u, t, it) -> t == 0.06, affect!)
            prob = ODEProblem(quadratic_parameter!, [1.0], (0.0, 0.15), [-1.0])
            sol = solve(
                prob, TaylorRadauLA5(); callback = cb, tstops = [0.06],
                dtmax = 0.01, reltol, abstol = reltol / 1000
            )
            @test SciMLBase.successful_retcode(sol)
            @test sol.t[end] == 0.15
            @test events[] == 1
            @test 0.06 in sol.t
            error = abs.(first.(sol.u) .- quadratic_exact.(sol.t))
            @test maximum(error[sol.t .<= 0.06]) <= 5.01reltol
            @test maximum(error[sol.t .> 0.06]) <= 5.01reltol
            @test error[end] <= 5.01reltol
            push!(errors, maximum(error))
        end
        # Once dtmax dominates, both runs can already be below this error scale.
        @test errors[2] <= max(errors[1] / 2, 1.0e-10)
    end

    parameter_rate(p::Number) = p < -1 ? 2p : p
    parameter_rate(p) = parameter_rate(p[1])
    function linear_parameter!(du, u, p, t)
        du[1] = parameter_rate(p) * u[1]
        return nothing
    end
    linear_parameter(u, p, t) = parameter_rate(p) * u

    @testset "Dictionary and view snapshots track changes" begin
        dict_rate!(du, u, p, t) = (du[1] = p[:rate] * u[1]; nothing)
        view_rate!(du, u, p, t) = (du[1] = p[1] * u[1]; nothing)
        rates = [0.0, -1.0, 0.0]
        for (f, p, k) in (
                (dict_rate!, Dict(:rate => -1.0), :rate),
                (view_rate!, view(rates, 2:2), 1),
            )
            problem = ODEProblem(f, [1.0], (0.0, 0.15), p)
            opts = (reltol = 1.0e-8, abstol = 1.0e-11, dtmax = 0.01)
            initial = solve(problem, TaylorRadauLA5(); opts...)
            @test SciMLBase.successful_retcode(initial)
            @test only(initial.u[end]) ≈ exp(-0.15) atol = 1.0e-9
            cb = DiscreteCallback(
                (u, t, it) -> t == 0.06,
                it -> (it.p[k] = -2.0; SciMLBase.derivative_discontinuity!(it, true))
            )
            sol = solve(problem, TaylorRadauLA5(); opts..., callback = cb, tstops = [0.06])
            @test SciMLBase.successful_retcode(sol)
            @test only(sol.u[end]) ≈ exp(-0.24) atol = 1.0e-9
            p[k] = -3.0
            again = solve(problem, TaylorRadauLA5(); opts...)
            @test SciMLBase.successful_retcode(again)
            @test only(again.u[end]) ≈ exp(-0.45) atol = 1.0e-9
        end
    end

    @testset "Vector mutation, scalar replacement and restarts" begin
        for stages in (:auto, :reduced, :derivative), T in (Float32, Float64)
            alg = TaylorRadauLA5(; stages)
            rt = T === Float32 ? T(1.0e-5) : T(1.0e-8)
            rates = T[-1, -1.4, -0.6, -1]
            times = T[0.04, 0.08, 0.12]
            stop = T(0.16)
            starts, stops = [zero(T); times], [times; stop]
            rate_integral(t) = sum(
                parameter_rate(rates[i]) * max(0, min(t, stops[i]) - starts[i])
                    for i in eachindex(rates)
            )
            for iip in (true, false)
                prob = iip ?
                    ODEProblem(linear_parameter!, T[1], (zero(T), stop), T[rates[1]]) :
                    ODEProblem(linear_parameter, one(T), (zero(T), stop), rates[1])
                events = Ref(0)
                affect! = function (it)
                    events[] += 1
                    if iip
                        if events[] == 2
                            it.p = T[rates[events[] + 1]]
                            it.u[1] *= T(0.75)
                        else
                            it.p[1] = rates[events[] + 1]
                        end
                    else
                        it.p = rates[events[] + 1]
                    end
                    return SciMLBase.derivative_discontinuity!(it, true)
                end
                cb = DiscreteCallback((u, t, it) -> t in times, affect!)
                sol = solve(
                    prob, alg; callback = cb, tstops = times,
                    dtmax = T(0.01), abstol = rt / 100, reltol = rt
                )
                @test SciMLBase.successful_retcode(sol)
                @test sol.t[end] == stop
                @test events[] == length(times)
                for (t, u) in zip(sol.t, sol.u)
                    # The callback saves both sides of the state jump at that node.
                    iip && t == times[2] && continue
                    scale = iip && t > times[2] ? T(0.75) : one(T)
                    @test (iip ? only(u) : u) ≈ scale * exp(rate_integral(t)) atol = 8rt rtol = 0
                end

                if iip
                    restart = init(remake(prob; p = T[-1]), alg; abstol = rt / 100, reltol = rt)
                    for rate in rates[1:2]
                        restart.p[1] = rate
                        SciMLBase.reinit!(restart)
                        again = solve!(restart)
                        @test SciMLBase.successful_retcode(again)
                        @test only(again.u[end]) ≈ exp(parameter_rate(rate) * stop) atol = 8rt rtol = 0
                    end
                end
            end
        end
    end

    @testset "A rejected trial keeps the new parameters" begin
        prob = ODEProblem(linear_parameter!, [1.0], (0.0, 0.1), [-1.0])
        old_rejects = Ref(-1)
        cb = DiscreteCallback(
            (u, t, it) -> t == 0.04,
            it -> begin
                old_rejects[] = it.stats.nreject
                it.p[1] = -100.0
                SciMLBase.derivative_discontinuity!(it, true)
                SciMLBase.set_proposed_dt!(it, 0.02)
            end
        )
        sol = solve(
            prob, TaylorRadauLA5(); callback = cb, tstops = [0.04],
            dtmax = 0.02, reltol = 1.0e-9, abstol = 1.0e-12
        )
        @test SciMLBase.successful_retcode(sol)
        @test sol.t[end] == 0.1
        @test 0 <= old_rejects[] < sol.stats.nreject
        exact(t) = exp(-min(t, 0.04) - 200 * max(0, t - 0.04))
        @test maximum(abs(only(u) - exact(t)) for (t, u) in zip(sol.t, sol.u)) <= 8.0e-9
    end
end
