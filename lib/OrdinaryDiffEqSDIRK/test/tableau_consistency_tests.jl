using OrdinaryDiffEqSDIRK
using OrdinaryDiffEqNonlinearSolve: HomotopyNonlinearSolveAlg, NLAnderson, NLFunctional,
    NLNewton, NonlinearSolveAlg
using Test

const SDIRK = OrdinaryDiffEqSDIRK

@testset "SDIRK22 solves with the two-stage L-stable tableau" begin
    alg = SDIRK22()
    @test alg isa SDIRK22

    f(u, λ, t) = λ * u
    f!(du, u, λ, t) = (du .= λ .* u)
    # Apply the tableau in Kennedy and Carpenter (2016), Eq. (221), to u' = λu.
    γ = (2 - sqrt(2.0)) / 2
    amplification(q) = (1 + (1 - 2γ) * q) / (1 - γ * q)^2
    λ = -1.0e4
    unsmoothed_alg = SDIRK22(smooth_est = false)
    for prob in (ODEProblem(f, 1.0, (0.0, 1.0), λ), ODEProblem(f!, [1.0], (0.0, 1.0), λ))
        sol = solve(prob, alg; dt = 1.0, adaptive = false)
        @test SciMLBase.successful_retcode(sol)
        @test first(sol.u[end]) ≈ amplification(λ) atol = 1.0e-12

        sol = solve(
            remake(prob; p = -1.0), unsmoothed_alg; dt = 1.0, reltol = 1.0e-6, abstol = 1.0e-8
        )
        @test SciMLBase.successful_retcode(sol)
        @test sol.stats.nreject > 0
        @test first(sol.u[end]) ≈ exp(-1.0) atol = 1.0e-6

        default_sol = solve(remake(prob; p = -1.0), alg; dt = 1.0, reltol = 1.0e-6, abstol = 1.0e-8)
        @test default_sol.stats.naccept < 100
    end

    setprecision(BigFloat, 256) do
        prob = ODEProblem((u, p, t) -> t, BigFloat(0), (BigFloat(0), BigFloat(1)))
        sol = solve(prob, alg; dt = BigFloat(1), adaptive = false)
        @test sol.u[end] ≈ big"0.5" atol = big"1e-55" rtol = 0
    end

    stiff_prob = ODEProblem((u, p, t) -> -10000u, 1.0, (0.0, 1.0))
    stiff_sol = solve(stiff_prob, alg; dt = 1.0, reltol = 1.0e-6, abstol = 1.0e-8)
    @test stiff_sol.stats.naccept < 100
    @test abs(stiff_sol.u[end]) < 1.0e-12
    @test !unsmoothed_alg.smooth_est

    limiter_calls = Ref(0)
    limiter = (u, integrator, p, t) -> (limiter_calls[] += 1)
    limited_alg = SDIRK22(; step_limiter! = limiter)
    limited_integrator = init(
        ODEProblem(f!, [1.0], (0.0, 1.0), -1.0), limited_alg; dt = 0.25, adaptive = false
    )
    @test limited_integrator.cache.step_limiter! === limiter
    solve!(limited_integrator)
    @test limiter_calls[] == 4
end

@testset "SDIRK22 on rational time grids" begin
    backends = (
        NLNewton(), NonlinearSolveAlg(), NLFunctional(), NLAnderson(),
        HomotopyNonlinearSolveAlg(),
    )
    # Two steps of the tableau applied to u' = g(t).
    γ = 1 - 1 / sqrt(big(2))
    quadrature(g, h) = sum(n -> h * ((1 - γ) * g((n + γ) * h) + γ * g((n + 1) * h)), 0:1)

    for nlsolve in backends, (g, dt) in ((identity, 1 // 10008), (t -> t^2, 1 // 5000))
        for prob in (
                ODEProblem((u, p, t) -> g(t), 0.0, (0 // 1, 2dt)),
                ODEProblem((du, u, p, t) -> (du .= g(t)), [0.0], (0 // 1, 2dt)),
            )
            sol = solve(prob, SDIRK22(; nlsolve); dt, adaptive = false)
            @test SciMLBase.successful_retcode(sol)
            @test eltype(sol.t) == Rational{Int}
            @test sol.t == [0 // 1, dt, 2dt]
            @test first(sol.u[end]) ≈ quadrature(g, big(dt)) rtol = 1.0e-7
        end
    end

    stage_times = Rational{Int}[]
    predictor = (uprev, p, t, dt) -> (push!(stage_times, t); uprev)
    prob = ODEProblem((u, p, t) -> t, 0.0, (0 // 1, 1 // 5))
    solve(prob, SDIRK22(nlsolve = NLNewton(; predictor)); dt = 1 // 10, adaptive = false)
    @test stage_times[2:2:end] == [1 // 10, 1 // 5]
    @test stage_times[1:2:end] ≈ [γ / 10, (1 + γ) / 10] rtol = 1.0e-7

    # A float stop time has a power-of-two denominator.
    sol = solve(
        ODEProblem((u, p, t) -> -u, 1.0, (0 // 1, 1 // 1)), SDIRK22();
        dt = 1 // 8, adaptive = false, tstops = [0.3]
    )
    @test SciMLBase.successful_retcode(sol)
    @test sol.t[end] == 1

    decay!(du, u, p, t) = (du .= p[1] .* u)
    for nlsolve in backends
        u0 = [1.0]
        prob = ODEProblem(decay!, u0, (0 // 1, 1 // 1), [-1.0])
        kwargs = (; dt = 1 // 4, adaptive = false, tstops = [3 // 8])
        integrator = init(prob, SDIRK22(; nlsolve); kwargs...)
        solve!(integrator)
        integrator.p[1] = -5.0
        reinit!(integrator)
        solve!(integrator)
        fresh = solve(remake(prob; p = [-5.0]), SDIRK22(; nlsolve); kwargs...)
        @test integrator.sol.t == fresh.t
        @test integrator.sol.u == fresh.u
        @test u0 == [1.0]
    end
end

all_algs = [
    ImplicitEuler(), ImplicitMidpoint(), Trapezoid(), TRBDF2(), SDIRK2(), SDIRK22(),
    Kvaerno3(), KenCarp3(), Cash4(), Hairer4(), Hairer42(), SSPSDIRK2(),
    Kvaerno4(), Kvaerno5(), KenCarp4(), KenCarp47(), KenCarp5(), KenCarp58(),
    ESDIRK54I8L2SA(), SFSDIRK4(), SFSDIRK5(), SFSDIRK6(), SFSDIRK7(), SFSDIRK8(),
    ESDIRK325L2SA(), ESDIRK436L2SA2(), ESDIRK437L2SA(), ESDIRK547L2SA2(), ESDIRK659L2SA(),
    CFNLIRK3(), ARS343(), ARS222(), ARS232(), ARS443(),
    IMEXSSP222(), IMEXSSP2322(), IMEXSSP3332(), IMEXSSP3433(), BHR553(),
]

@testset "Tableau embedded-pair consistency" begin
    for alg in all_algs
        tab = SDIRK.ESDIRKIMEXTableau(alg, Float64, Float64)
        @testset "$(nameof(typeof(alg)))" begin
            @test isapprox(sum(tab.bi), 1; atol = 1.0e-9)
            isempty(tab.btilde) && continue
            @test isapprox(sum(tab.btilde), 0; atol = 1.0e-9)
        end
    end
end

@testset "Kvaerno stage-2 abscissa equals the Ai row sum" begin
    for alg in (Kvaerno3(), Kvaerno4(), Kvaerno5())
        tab = SDIRK.ESDIRKIMEXTableau(alg, Float64, Float64)
        @test tab.c[2] ≈ sum(tab.Ai[2, :]) atol = 1.0e-9
    end
end

@testset "Non-IMEX methods solve a SplitODEProblem as f1 + f2" begin
    # A method with no explicit part has nowhere to put `f2`, so it integrates the combined
    # right-hand side, the way a non-split solve of the same method does. Before #4149 the
    # explicit accumulator ran anyway and indexed the empty `Ae`/`be`/`split_guess`.
    f1 = (du, u, p, t) -> (du .= -u)
    f2 = (du, u, p, t) -> (du .= 0.1 .* u)
    psplit = SplitODEProblem(f1, f2, [1.0], (0.0, 1.0))
    pcomb = ODEProblem((du, u, p, t) -> (du .= -0.9 .* u), [1.0], (0.0, 1.0))

    for alg in all_algs
        SDIRK.issplit(alg) && continue
        @testset "$(nameof(typeof(alg)))" begin
            a = solve(psplit, alg; dt = 0.01, adaptive = false)
            b = solve(pcomb, alg; dt = 0.01, adaptive = false)
            @test SciMLBase.successful_retcode(a)
            @test a.u[end] ≈ b.u[end] rtol = 1.0e-12
        end
    end
end

@testset "Tableau builders specialize on the element types" begin
    # Julia does not specialize on an argument declared `T` or `T::Type` that is only passed
    # on to other calls, so such a builder dispatches its array construction at run time and
    # compiles it on the first solve instead of in the package image. Only `::Type{T}` and
    # `::Type{<:X}` are specialized on.
    # Julia does not specialize on a `Type` argument that is only passed on to other calls,
    # so an untyped `(T, T2)` builder dispatches its array construction at run time and
    # compiles it on the first solve instead of in the package image.
    builders = [
        getfield(SDIRK, name) for name in names(SDIRK; all = true)
            if endswith(string(name), "Tableau") && name !== :ESDIRKIMEXTableau &&
            getfield(SDIRK, name) isa Function
    ]
    @test !isempty(builders)
    for builder in builders, m in methods(builder)
        eltype_args = Base.unwrap_unionall(m.sig).parameters[(end - 1):end]
        @test all(p -> p !== Type && p <: Type, eltype_args)
        @test m.sig <: Union{Tuple{Any, Type, Type}, Tuple{Any, Any, Type, Type}}
    end

    sig = Base.unwrap_unionall(only(methods(SDIRK.KenCarp4ESDIRKIMEXTableau)).sig)
    @test !(sig.parameters[2] isa UnionAll) && sig.parameters[2] <: Type
    @test !(sig.parameters[3] isa UnionAll) && sig.parameters[3] <: Type

    # Disable package caches and inlining so the trace observes the builder compiled
    # for this call, including when the package's normal workload already covers it.
    code = """
    using OrdinaryDiffEqSDIRK
    OrdinaryDiffEqSDIRK.KenCarp4ESDIRKIMEXTableau(Float64, Float64)
    """
    mktemp() do trace_path, _
        cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(dirname(Base.active_project()))
            --compiled-modules=no --compile=yes --inline=no --trace-compile=$trace_path -e $code`
        run(cmd)
        trace = read(trace_path, String)
        builder = "typeof(OrdinaryDiffEqSDIRK.KenCarp4ESDIRKIMEXTableau)"
        @test occursin("precompile(Tuple{$builder, Type{Float64}, Type{Float64}})", trace) ||
            occursin("precompile(Tuple{$builder, Core.TypeEgal{Float64}, Core.TypeEgal{Float64}})", trace)
    end
end
