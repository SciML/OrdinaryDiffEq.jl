using OrdinaryDiffEqSDIRK, LinearAlgebra
using ADTypes: AutoForwardDiff
import DifferentiationInterface as DI
using Test

const SDIRK = OrdinaryDiffEqSDIRK

all_algs = [
    ImplicitEuler(), ImplicitMidpoint(), Trapezoid(), TRBDF2(), SDIRK2(),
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

@testset "A step ends with the derivative at the new solution" begin
    forced!(du, u, p, t) = (du[1] = cos(t) - u[1]^2; nothing)
    forced(u, p, t) = [cos(t) - u[1]^2]
    cases = Any[(alg, forced!) for alg in all_algs]
    append!(cases, [(alg, forced) for alg in (SDIRK2(), SSPSDIRK2(), SFSDIRK4())])
    for (alg, rhs) in cases
        @testset "$(nameof(typeof(alg)))" begin
            integrator = init(ODEProblem(rhs, [1.0], (0.0, 1.0)), alg; dt = 0.1, adaptive = false)
            step!(integrator)
            @test integrator.fsallast ≈ forced(integrator.u, nothing, integrator.t)
        end
    end
    # `2u' = -2u`: storing `f(u)` instead of `du/dt` drops the dense output to first order.
    decay!(du, u, p, t) = (du[1] = -2 * u[1]; nothing)
    decay(u, p, t) = [-2 * u[1]]
    mm_algs = (
        SFSDIRK4(), SFSDIRK5(), SFSDIRK6(), SFSDIRK7(), SFSDIRK8(),
        SDIRK2(), SSPSDIRK2(),
    )
    for alg in mm_algs, rhs in (decay!, decay)
        @testset "$(nameof(typeof(alg))) mass matrix, $(nameof(rhs))" begin
            errs = map((1 / 32, 1 / 64)) do dt
                f = ODEFunction(rhs; mass_matrix = Diagonal([2.0]))
                sol = solve(ODEProblem(f, [1.0], (0.0, 1.0)), alg; dt, adaptive = false)
                maximum(t -> abs(sol(t)[1] - exp(-t)), (0.5:dt:(1 - dt)) .+ dt / 4)
            end
            @test log2(errs[1] / errs[2]) > 1.5
        end
    end
end

@testset "Endpoint derivative with identity mass matrices" begin
    ramp!(du, u, p, t) = (du[1] = t; nothing)
    ramp(u, p, t) = [t]
    matrices = (
        I, 1.0I, Diagonal([1.0]), Matrix{Float64}(I, 1, 1),
        SciMLBase.MatrixOperator(Diagonal([1.0])),
    )
    for mass_matrix in matrices, rhs in (ramp!, ramp)
        @testset "$(typeof(mass_matrix)), $(nameof(rhs))" begin
            f = ODEFunction(rhs; mass_matrix)
            prob = ODEProblem(f, [0.0], (0.0, 0.75))
            dt = 1 / 8
            for alg in (ImplicitMidpoint(), IMEXSSP222(), IMEXSSP3332(), IMEXSSP3433())
                @testset "$(nameof(typeof(alg)))" begin
                    integrator = init(prob, alg; dt, adaptive = false)
                    step!(integrator)
                    @test integrator.fsallast ≈ ramp(integrator.u, nothing, integrator.t)
                    @test get_du(integrator)[1] == integrator.t

                    sol = solve(prob, alg; dt, adaptive = false)
                    t = 5dt / 4
                    @test sol(t)[1] ≈ t^2 / 2 atol = 1.0e-12
                    @test sol(t, Val{1})[1] ≈ t atol = 1.0e-12
                end
            end

            for alg in (SDIRK2(), SSPSDIRK2(), SFSDIRK4())
                integrator = init(prob, alg; dt, adaptive = false)
                step!(integrator)
                @test get_du(integrator)[1] == integrator.t
            end

            hits = Float64[]
            condition(u, t, integrator) = get_du(integrator)[1] >= 0.75
            callback = DiscreteCallback(condition, integrator -> push!(hits, integrator.t))
            solve(prob, ImplicitMidpoint(); dt, adaptive = false, callback)
            @test hits == [0.75]
        end
    end
end

@testset "ImplicitMidpoint endpoint with a mixed-scale mass matrix" begin
    function ramp!(du, u, p, t)
        du[1] = t
        du[2] = zero(t)
        return nothing
    end
    ramp(u, p, t) = [t, zero(t)]
    diagonal = Diagonal([1.0, 2.0])
    dt = 1 / 8
    for mass_matrix in (diagonal, SciMLBase.MatrixOperator(diagonal)), rhs in (ramp!, ramp)
        @testset "$(typeof(mass_matrix)), $(nameof(rhs))" begin
            prob = ODEProblem(ODEFunction(rhs; mass_matrix), zeros(2), (0.0, 0.5))
            integrator = init(prob, ImplicitMidpoint(); dt, adaptive = false)
            step!(integrator)
            @test get_du(integrator) == [dt, 0.0]

            sol = solve(prob, ImplicitMidpoint(); dt, adaptive = false)
            t = 5dt / 4
            @test sol(t) ≈ [t^2 / 2, 0.0] atol = 1.0e-12
            @test sol(t, Val{1}) ≈ [t, 0.0] atol = 1.0e-12

            hits = Float64[]
            condition(u, t, integrator) = get_du(integrator)[1] >= dt
            callback = DiscreteCallback(condition, integrator -> push!(hits, integrator.t))
            solve(prob, ImplicitMidpoint(); dt, adaptive = false, callback)
            @test first(hits) == dt
        end
    end
end

@testset "SDIRK2 and SSPSDIRK2 endpoint with a mixed-scale mass matrix" begin
    function ramp!(du, u, p, t)
        du .= (p * u[2], 1, 2)
        return nothing
    end
    ramp(u, p, t) = [p * u[2], 1, 2]
    dt = 1 / 8
    diagonal = Diagonal([1.0, 1.0, 2.0])
    for mass_matrix in (diagonal, SciMLBase.MatrixOperator(diagonal), Matrix(diagonal)),
            rhs in (ramp!, ramp), alg in (SDIRK2(), SSPSDIRK2())
        @testset "$(nameof(typeof(alg))), $(typeof(mass_matrix)), $(nameof(rhs))" begin
            prob = ODEProblem(ODEFunction(rhs; mass_matrix), zeros(3), (0.0, 0.5), 1.0)
            integrator = init(prob, alg; dt, adaptive = false)
            step!(integrator)
            @test integrator.u ≈ [dt^2 / 2, dt, dt]
            @test get_du(integrator) ≈ [dt, 1, 1]

            t = 5dt / 4
            sol = solve(prob, alg; dt, adaptive = false)
            @test sol(t) ≈ [t^2 / 2, t, t]
            @test sol(t, Val{1}) ≈ [t, 1, 1]

            dense_first(p) = solve(remake(prob; p), alg; dt, adaptive = false)(t)[1]
            @test DI.derivative(dense_first, AutoForwardDiff(), 1.0) ≈ t^2 / 2

            hits = Float64[]
            condition(u, t, integrator) = get_du(integrator)[1] >= dt
            callback = DiscreteCallback(condition, integrator -> push!(hits, integrator.t))
            solve(prob, alg; dt, adaptive = false, callback)
            @test first(hits) == dt
        end
    end

    @testset "Coupled mass matrix endpoint slope" begin
        mass_matrix = [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 1.0 1.0]
        for rhs in (ramp!, ramp), alg in (SDIRK2(), SSPSDIRK2())
            prob = ODEProblem(ODEFunction(rhs; mass_matrix), zeros(3), (0.0, 0.5), 1.0)
            integrator = init(prob, alg; dt, adaptive = false)
            step!(integrator)
            @test get_du(integrator) ≈ [dt, 1, 1]
        end
    end
end

@testset "SDIRK2 and SSPSDIRK2 stage slope with a singular mass matrix" begin
    function constrained!(du, u, p, t)
        du .= (1, u[2] - u[1])
        return nothing
    end
    constrained(u, p, t) = [1, u[2] - u[1]]
    dt = 1 / 8
    diagonal = Diagonal([1.0, 0.0])
    for mass_matrix in (diagonal, Matrix(diagonal)), rhs in (constrained!, constrained),
            alg in (SDIRK2(), SSPSDIRK2())
        f = ODEFunction(rhs; mass_matrix)
        integrator = init(ODEProblem(f, zeros(2), (0.0, 0.5)), alg; dt, adaptive = false)
        step!(integrator)
        @test integrator.u ≈ [dt, dt]
        @test get_du(integrator) ≈ [1.0, 1.0]
    end
end

@testset "SFSDIRK4 endpoint after a callback changes the mass matrix" begin
    forcing!(du, u, p, t) = (du[1] = 1; nothing)
    forcing(u, p, t) = [1.0]
    dt = 1 / 8
    for wrap in (identity, SciMLBase.MatrixOperator), rhs in (forcing!, forcing),
            coefficient in (1.0, 2.0)
        @testset "$(wrap), $(nameof(rhs)), coefficient = $coefficient" begin
            diagonal = Diagonal([1.0])
            f = ODEFunction(rhs; mass_matrix = wrap(diagonal))
            prob = ODEProblem(f, [0.0], (0.0, 0.5))
            condition(u, t, integrator) = t == 2dt
            callback = DiscreteCallback(condition, integrator -> (diagonal.diag[1] = coefficient))
            integrator = init(prob, SFSDIRK4(); dt, adaptive = false, callback)
            step!(integrator)
            @test get_du(integrator) ≈ [1.0]
            step!(integrator)
            step!(integrator)
            @test integrator.u ≈ [2dt + dt / coefficient]
            @test get_du(integrator) ≈ [inv(coefficient)]
        end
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
