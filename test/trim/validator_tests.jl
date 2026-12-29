@testset "Trim validator and project generation" begin
    exact = ["$t,$(exp(-t)),$(2exp(-t) - exp(-2t))" for t in 0:0.1:10]
    @test valid_output(exact)
    @test !valid_output(["$t,1.0,1.0" for t in 0:0.1:10])
    @test !valid_output(exact[1:10:end])
    @test !valid_output(exact[1:(end - 1)])
    for bad in ("0.0,NaN,1.0", "0.0,Inf,1.0", "bad,1.0,1.0", "0.0,1.0")
        @test !valid_output(vcat([bad], exact[2:end]))
    end
    shifted = copy(exact)
    shifted[2] = exact[3]
    @test !valid_output(shifted)

    for cfg in values(SOLVER_CONFIGS)
        project = TOML.parse(generate_project_toml(cfg))
        solvers = filter(startswith("OrdinaryDiffEq"), collect(keys(project["deps"])))
        @test solvers == [cfg.pkg]
        @test keys(project["sources"]) == Set([cfg.pkg, "DiffEqBase"])
        @test haskey(project["deps"], "ADTypes") == (cfg.pkg != "OrdinaryDiffEqTsit5")
    end

    # A runnable program with plausible but frozen output must fail validation.
    mktempdir() do dir
        source = joinpath(dir, "wrong.jl")
        write(source, "write(ARGS[1], join([string(t, \",1.0,1.0\") for t in 0:0.1:10], \"\\n\"))")
        output = joinpath(dir, "wrong.csv")
        run(`$(Base.julia_cmd()) --startup-file=no $source $output`)
        @test !valid_output(readlines(output))
    end
end

@testset "Known trim verifier failures" begin
    main = joinpath(TRIM_DIR, "fbdf", "main.jl")
    failure = ErrorException("Failed to compile $(abspath(main))")
    jacobian = """
    Verifier error #1: unresolved call from statement DifferentiationInterface.prepare_jacobian(...)
    Stacktrace:
        @ OrdinaryDiffEqDifferentiation /checkout/lib/OrdinaryDiffEqDifferentiation/src/derivative_wrappers.jl:252
    """
    controller = """
    Verifier error #2: unresolved call from statement OrdinaryDiffEqCore.CompositeController(...)
    Stacktrace:
        @ OrdinaryDiffEqCore /checkout/lib/OrdinaryDiffEqCore/src/alg_utils.jl:798
    """
    for name in KNOWN_BROKEN_SOLVERS
        @test is_known_trim_failure(failure, name, main, jacobian)
    end
    @test is_known_trim_failure(failure, "auto", main, jacobian * controller)
    @test !is_known_trim_failure(failure, "tsit5", main, jacobian)
    @test !is_known_trim_failure(failure, "fbdf", main, controller)
    @test !is_known_trim_failure(failure, "fbdf", main, "file not found")
    @test !is_known_trim_failure(failure, "fbdf", main, jacobian * "ERROR: missing dependency\n")
    @test !is_known_trim_failure(failure, "fbdf", main, jacobian * "Verifier error #2: unrelated call\n")
    @test !is_known_trim_failure(failure, "fbdf", main, replace(jacobian, "derivative_wrappers.jl" => "other.jl"))
    @test !is_known_trim_failure(ErrorException("Error encountered during instantiate/precompile of app project."), "fbdf", main, jacobian)
    @test !is_known_trim_failure(ArgumentError("missing fixture"), "fbdf", main, jacobian)
    @test !is_known_trim_failure(failure, "fbdf", "missing.jl", jacobian)
end
