using OrdinaryDiffEq, Test
using GlobalDiffEq: GLEE23
using ImplicitDiscreteSolve: IDSolve
using OrdinaryDiffEqAdamsBashforthMoulton: AB3
using OrdinaryDiffEqBDF: DImplicitEuler
using OrdinaryDiffEqExplicitRK: ExplicitRK
using OrdinaryDiffEqExponentialRK: ETD2
using OrdinaryDiffEqExtrapolation: AitkenNeville, ExtrapolationMidpointDeuflhard, ImplicitEulerExtrapolation
using OrdinaryDiffEqFeagin: Feagin10
using OrdinaryDiffEqFIRK: RadauIIA5
using OrdinaryDiffEqFunctionMap: FunctionMap
using OrdinaryDiffEqHighOrderRK: DP8
using OrdinaryDiffEqIMEXMultistep: CNAB2
using OrdinaryDiffEqLinear: MagnusNC6
using OrdinaryDiffEqLowOrderRK: RK4, BS5, Heun
using OrdinaryDiffEqLowStorageRK: CarpenterKennedy2N54, TSLDDRK74
using OrdinaryDiffEqMultirate: MRIGARKERK33a
using OrdinaryDiffEqMultirateImplicit: MRIGARKIRK21a, MRIGARKESDIRK46a
using OrdinaryDiffEqNewmark: NewmarkBeta
using OrdinaryDiffEqNordsieck: JVODE_BDF
using OrdinaryDiffEqPRK: KuttaPRK2p5
using OrdinaryDiffEqQPRK: QPRK98
using OrdinaryDiffEqRKIP: RKIP
using OrdinaryDiffEqRKN: Nystrom4
using OrdinaryDiffEqRosenbrock: Rosenbrock32
using OrdinaryDiffEqSDC: SDC
using OrdinaryDiffEqSDIRK: ImplicitEuler, TRBDF2
using OrdinaryDiffEqSIMDRK: MER5v2
using OrdinaryDiffEqSSPRK: SSPRK33
using OrdinaryDiffEqStabilizedIRK: IRKC
using OrdinaryDiffEqStabilizedRK: ROCK2
using OrdinaryDiffEqTaylorSeriesImplicit: ImplicitTaylor
using SciMLBase: DAEProblem, ImplicitDiscreteProblem
using SciMLOperators: MatrixOperator, ScalarOperator

function check_clipped_endpoint(
        alg, make_problem, inplace; tstart = -1.0, forward = true, adaptive = false,
        u0 = [0.0], rate = -10, stage_limiter = false, solve_kwargs...
    )
    times = Float64[]
    times_lock = ReentrantLock()
    function record_time(t)
        @lock times_lock push!(times, t)
        return nothing
    end
    function rhs!(du, u, p, t)
        t isa AbstractFloat && record_time(t)
        @. du = rate * u
        return nothing
    end
    function rhs(u, p, t)
        t isa AbstractFloat && record_time(t)
        return rate * u
    end

    direction = forward ? 1 : -1
    tstop = direction * oftype(tstart, 0.1)
    prob = make_problem(inplace ? rhs! : rhs, u0, (direction * tstart, tstop))
    if stage_limiter
        record_stage(u, integrator, p, t) = record_time(t)
        sol = solve(prob, alg; dt = direction * oftype(tstart, 1.1), adaptive, stage_limiter = record_stage, solve_kwargs...)
    else
        sol = solve(prob, alg; dt = direction * oftype(tstart, 1.1), adaptive, solve_kwargs...)
    end
    @test sol.t[end] == tstop
    return if forward
        @test maximum(times) == tstop
    else
        @test minimum(times) == tstop
    end
end

@testset "Clipped endpoint stage times" begin
    methods = (
        Tsit5(), Rodas5P(), Rosenbrock32(), Vern7(lazy = false),
        ExplicitRK(), RK4(), BS5(), DP8(), GLEE23(),
        Feagin10(), SSPRK33(), ROCK2(), KuttaPRK2p5(), QPRK98(),
        ImplicitEuler(), TRBDF2(), FBDF(), SDC(),
        AitkenNeville(), ExtrapolationMidpointDeuflhard(), ImplicitEulerExtrapolation(), FunctionMap(),
    )
    @testset "$(nameof(typeof(alg))) (in-place = $inplace)" for alg in methods, inplace in (true, false)
        check_clipped_endpoint(alg, ODEProblem, inplace)
    end
    @testset "Heun endpoint (in-place = $inplace)" for inplace in (true, false)
        check_clipped_endpoint(Heun(), ODEProblem, inplace; stage_limiter = inplace)
    end
    @testset "Adaptive Rosenbrock23 (in-place = $inplace)" for inplace in (true, false)
        check_clipped_endpoint(Rosenbrock23(), ODEProblem, inplace; adaptive = true)
    end
    @testset "Stiff collocation (in-place = $inplace)" for inplace in (true, false)
        check_clipped_endpoint(RadauIIA5(), ODEProblem, inplace; u0 = [1.0])
    end
    @testset "Implicit Taylor (in-place = $inplace)" for inplace in (true, false)
        check_clipped_endpoint(ImplicitTaylor(), ODEProblem, inplace)
        check_clipped_endpoint(ImplicitTaylor(order = Val(1), order_q = Val(1)), ODEProblem, inplace)
    end
    @testset "DAE residual (in-place = $inplace)" for inplace in (true, false)
        function make_problem(f, u, tspan)
            residual = if inplace
                function (out, du, u, p, t)
                    f(out, u, p, t)
                    @. out = du - out
                    return nothing
                end
            else
                (du, u, p, t) -> du - f(u, p, t)
            end
            return DAEProblem(residual, -u, u, tspan; differential_vars = [true])
        end
        check_clipped_endpoint(DImplicitEuler(), make_problem, inplace; u0 = [1.0], rate = -1)
    end
    @testset "Implicit discrete residual (in-place = $inplace)" for inplace in (true, false)
        times = Float64[]
        function residual!(resid, u_next, u, p, t)
            push!(times, t)
            resid .= u_next .- u
            return nothing
        end
        function residual(u_next, u, p, t)
            push!(times, t)
            return u_next - u
        end
        tstop = 0.1
        prob = ImplicitDiscreteProblem(inplace ? residual! : residual, [1.0], (-1.0, tstop); dt = 1.1)
        sol = solve(prob, IDSolve(); adaptive = false)
        @test sol.t[end] == tstop
        @test maximum(times) == tstop
    end
    @testset "Low storage" begin
        check_clipped_endpoint(CarpenterKennedy2N54(), ODEProblem, false)
        check_clipped_endpoint(CarpenterKennedy2N54(), ODEProblem, true; stage_limiter = true)
        check_clipped_endpoint(TSLDDRK74(), ODEProblem, true)
    end
    @testset "Multistep (in-place = $inplace)" for inplace in (true, false)
        check_clipped_endpoint(AB3(), ODEProblem, inplace; tstart = -4.3)
        check_clipped_endpoint(JVODE_BDF(), ODEProblem, inplace; adaptive = true, u0 = [1.0], rate = -0.01)
    end
    @testset "Split $(nameof(typeof(alg))) (in-place = $inplace)" for alg in (
                CNAB2(), IRKC(eigen_est = integrator -> (integrator.eigen_est = 10.0)),
                MRIGARKERK33a(m = 4), MRIGARKIRK21a(m = 4),
            ), inplace in (true, false)
        make_problem(f, u, tspan) = SplitODEProblem(f, f, u, tspan)
        check_clipped_endpoint(alg, make_problem, inplace)
    end
    @testset "Float32 multirate $(nameof(typeof(alg))) (in-place = $inplace)" for alg in (
                MRIGARKERK33a(m = 6), MRIGARKESDIRK46a(m = 6),
            ), inplace in (true, false)
        make_problem(f, u, tspan) = SplitODEProblem(f, f, u, tspan)
        check_clipped_endpoint(alg, make_problem, inplace; tstart = -1.0f0, u0 = [0.0f0])
    end
    @testset "Linear split $(nameof(typeof(alg))) (in-place = $inplace)" for alg in (
                ETD2(), RKIP(1.0e-3, 1.1),
            ), inplace in (true, false)
        function make_problem(f, u, tspan)
            operator = alg isa RKIP ? ScalarOperator(-1.0) : MatrixOperator(reshape([-1.0], 1, 1))
            return SplitODEProblem(operator, f, u, tspan)
        end
        check_clipped_endpoint(alg, make_problem, inplace)
    end
    @testset "Second-order $(nameof(typeof(alg))) (in-place = $inplace)" for alg in (
                Nystrom4(), NewmarkBeta(),
            ), inplace in (true, false)
        function make_problem(f, u, tspan)
            acceleration = if inplace
                (dv, v, x, p, t) -> f(dv, x, p, t)
            else
                (v, x, p, t) -> f(x, p, t)
            end
            return SecondOrderODEProblem(acceleration, zero(u), u, tspan)
        end
        check_clipped_endpoint(alg, make_problem, inplace)
    end
    @testset "Linear operator" begin
        times = Float64[]
        function update_matrix!(A, u, p, t)
            push!(times, t)
            return A
        end
        operator = MatrixOperator(reshape([-1.0], 1, 1); update_func! = update_matrix!)
        prob = ODEProblem(operator, [0.0], (-1.0, 0.1))
        sol = solve(prob, MagnusNC6(); dt = 1.1, adaptive = false)
        @test sol.t[end] == 0.1
        @test maximum(times) == 0.1
    end
    @testset "SIMD" begin
        check_clipped_endpoint(MER5v2(), ODEProblem, false)
    end
    @testset "Reverse Rosenbrock32 (in-place = $inplace)" for inplace in (true, false)
        check_clipped_endpoint(Rosenbrock32(), ODEProblem, inplace; forward = false)
    end
    @testset "Saveat $(nameof(typeof(alg))) (in-place = $inplace)" for alg in (
                Vern7(), Vern8(), Vern9(), CarpenterKennedy2N54(),
            ), inplace in (true, false)
        check_clipped_endpoint(alg, ODEProblem, inplace; saveat = [-0.5, 0.1])
    end

    @testset "Stage and step limiters at an interior stop" begin
        stages = Float64[]
        steps = Float64[]
        rhs!(du, u, p, t) = fill!(du, 0)
        function record_stage(u, integrator, p, t)
            push!(stages, t)
            return nothing
        end
        function record_step(u, integrator, p, t)
            push!(steps, t)
            return nothing
        end
        tstop = 0.1
        prob = ODEProblem(rhs!, [0.0], (-1.0, 0.3))
        integrator = init(
            prob, RK4(); dt = 1.1, adaptive = false, tstops = [tstop],
            stage_limiter = record_stage, step_limiter = record_step,
        )
        step!(integrator)
        @test integrator.t == tstop
        @test maximum(stages) == tstop
        @test steps == [tstop]
    end
end
