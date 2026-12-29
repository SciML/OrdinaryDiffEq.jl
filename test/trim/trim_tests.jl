# Trim (static-compilation) tests for OrdinaryDiffEq solver sub-packages.
#
# Each solver is compiled into a standalone native executable with
# JuliaC --trim=safe, then run and validated against known output.
#
# To add a new solver test, add a SolverConfig entry to SOLVER_CONFIGS.

using Test
using JuliaC
using TOML

@assert VERSION >= v"1.12.0" "Trim tests require Julia 1.12+"

const TRIM_DIR = @__DIR__
const LOG_DIR = joinpath(TRIM_DIR, "logs")

# ── Solver configuration ──────────────────────────────────────────────

Base.@kwdef struct SolverConfig
    pkg::String           # OrdinaryDiffEq sub-package exporting the solver
    uuid::String          # that package's UUID
    alg_type::String      # the algorithm struct name to import
    constructor::String   # Julia expression constructing the solver instance
    display_name::String  # human-readable name for log messages
end

const SOLVER_CONFIGS = Dict{String, SolverConfig}(
    "tsit5" => SolverConfig(
        pkg = "OrdinaryDiffEqTsit5",
        uuid = "b1df2697-797e-41e3-8120-5422d3b24e4a",
        alg_type = "Tsit5",
        constructor = "Tsit5()",
        display_name = "Tsit5",
    ),
    "fbdf" => SolverConfig(
        pkg = "OrdinaryDiffEqBDF",
        uuid = "6ad6398a-0878-4a85-9266-38940aa047c8",
        alg_type = "FBDF",
        constructor = "FBDF(autodiff = AutoForwardDiff(chunksize = 1), linsolve = LUFactorization())",
        display_name = "FBDF",
    ),
    "rodas5p" => SolverConfig(
        pkg = "OrdinaryDiffEqRosenbrock",
        uuid = "43230ef6-c299-4910-a778-202eb28ce4ce",
        alg_type = "Rodas5P",
        constructor = "Rodas5P(autodiff = AutoForwardDiff(chunksize = 1), linsolve = LUFactorization())",
        display_name = "Rodas5P",
    ),
    "auto" => SolverConfig(
        pkg = "OrdinaryDiffEqDefault",
        uuid = "50262376-6c5a-4cf5-baba-aaf4f84d72d7",
        alg_type = "DefaultODEAlgorithm",
        constructor = "DefaultODEAlgorithm(autodiff = AutoForwardDiff(chunksize = 1), linsolve = LUFactorization())",
        display_name = "DefaultODEAlgorithm",
    ),
)

const SOLVER_ORDER = ["tsit5", "fbdf", "rodas5p", "auto"]

# Path from a generated sub-project back to the monorepo lib/ directory.
# Generated projects live at test/trim/<solver>/, so ../../.. reaches the repo root.
const LIB_REL_PATH = "../../.."

# Only the selected solver is a direct dependency. Its [sources] entries
# resolve local solver dependencies transitively on Julia 1.12+.
const SHARED_DEPS = Dict(
    "DiffEqBase" => "2b5f629d-d688-5b77-993f-72d75c75574e",
    "SciMLBase" => "0bca4576-84f4-4d90-8ffe-ffa030f20462",
    "SciMLLogging" => "a6db7da4-7206-11f0-1eab-35f2a5dbe1d1",
)
const IMPLICIT_DEPS = Dict(
    "ADTypes" => "47edcb42-4c32-4615-8424-f2b9edc5f35b",
    "LinearSolve" => "7ed4a6bd-45f5-4d41-b270-4a48e9bafcae",
)

# ── Code generation ────────────────────────────────────────────────────

function generate_project_toml(cfg::SolverConfig)
    deps = copy(SHARED_DEPS)
    if cfg.pkg != "OrdinaryDiffEqTsit5"
        merge!(deps, IMPLICIT_DEPS)
    end
    deps[cfg.pkg] = cfg.uuid
    sources = Dict(cfg.pkg => "$LIB_REL_PATH/lib/$(cfg.pkg)")
    sources["DiffEqBase"] = "$LIB_REL_PATH/lib/DiffEqBase"

    deps_str = join(["$k = \"$v\"" for (k, v) in sort(collect(deps))], "\n")
    sources_str = join(["$k = {path = \"$v\"}" for (k, v) in sort(collect(sources))], "\n")

    return """
    [deps]
    $deps_str

    [sources]
    $sources_str
    """
end

function generate_main_jl(name::String, cfg::SolverConfig)
    implicit_imports = cfg.pkg == "OrdinaryDiffEqTsit5" ? "" :
        "using ADTypes: AutoForwardDiff\nusing LinearSolve: LUFactorization"
    # Fixed steps force Tsit5 to interpolate at saveat points inside steps.
    stepping = cfg.pkg == "OrdinaryDiffEqTsit5" ? "adaptive = false," : ""
    return """
    using $(cfg.pkg): $(cfg.alg_type)
    using SciMLBase: ODEProblem, ODEFunction, FullSpecialize, solve, successful_retcode
    using DiffEqBase: DEVerbosity
    using SciMLLogging: None
    $implicit_imports

    function coupled_decay!(du, u, p, t)::Nothing
        α, β = p
        du[1] = -α * u[1]
        du[2] = β * (u[1] - u[2])
        return nothing
    end

    function run_solve(outfile::String, α::Float64, β::Float64)::Int
        p = [α, β]
        u0 = [1.0, 1.0]
        tspan = (0.0, 10.0)

        # Keep the RHS and callback types concrete for static compilation.
        f = ODEFunction{true, FullSpecialize}(coupled_decay!)
        prob = ODEProblem(f, u0, tspan, p)
        solver = $(cfg.constructor)
        sol = solve(prob, solver; saveat = 0.1, abstol = 1e-10, reltol = 1e-10,
                    dt = 0.075, dtmax = 0.075, $stepping verbose = DEVerbosity(None()))
        successful_retcode(sol) || return -1

        io = open(outfile, "w")
        for i in eachindex(sol.t)
            print(io, sol.t[i], ",", sol.u[i][1], ",", sol.u[i][2], "\\n")
        end
        close(io)

        return length(sol.t)
    end

    function (@main)(args::Vector{String})::Int32
        if length(args) < 1
            Core.print(Core.stderr, "Usage: $(name) <outfile> [α] [β]\\n")
            return Int32(1)
        end
        outfile = args[1]
        α = length(args) >= 2 ? parse(Float64, args[2]) : 1.0
        β = length(args) >= 3 ? parse(Float64, args[3]) : 2.0

        n = run_solve(outfile, α, β)
        n < 0 && return Int32(1)
        Core.println("Solved coupled decay with $(cfg.display_name): \$(n) timesteps written to \$(outfile)")
        return Int32(0)
    end
    """
end

function generate_test_project(name::String, cfg::SolverConfig)
    test_dir = joinpath(TRIM_DIR, name)
    mkpath(test_dir)
    write(joinpath(test_dir, "Project.toml"), generate_project_toml(cfg))
    write(joinpath(test_dir, "main.jl"), generate_main_jl(name, cfg))
    # Remove stale Manifest so Pkg.instantiate picks up workspace changes
    manifest = joinpath(test_dir, "Manifest.toml")
    isfile(manifest) && rm(manifest)
    return test_dir
end

# ── Compile & validate ─────────────────────────────────────────────────

# #5459 fixes the implicit solvers' runtime-sized Jacobian chunk fallback.
# DefaultODEAlgorithm also has dynamic composite default_controller dispatch.
const KNOWN_BROKEN_SOLVERS = ("fbdf", "rodas5p", "auto")

function is_known_trim_failure(err, solver_name, main_jl, log::String)
    solver_name in KNOWN_BROKEN_SOLVERS || return false
    err isa ErrorException && err.msg == "Failed to compile $(abspath(main_jl))" || return false
    occursin(r"(?m)^(ERROR:|fatal:|Internal error:|LLVM ERROR:|signal \()", log) && return false
    blocks = split(log, r"(?m)^Verifier error #\d+:")
    length(blocks) > 1 || return false
    for block in blocks[2:end]
        diagnostic = first(split(block, '\n'; limit = 2))
        jacobian = (
            occursin("DifferentiationInterface.prepare_jacobian", diagnostic) ||
                occursin("OrdinaryDiffEqDifferentiation.evaluate_jacobian!", diagnostic)
        ) && occursin(r"@ OrdinaryDiffEqDifferentiation .*src/derivative_wrappers.jl:\d+", block)
        controller = solver_name == "auto" && (
            occursin("default_controller", diagnostic) ||
                occursin("OrdinaryDiffEqCore.CompositeController", diagnostic)
        ) && occursin(r"@ OrdinaryDiffEqCore .*src/alg_utils.jl:\d+", block)
        jacobian || controller || return false
    end
    return true
end

function compile_solver(solver_name::String, build_dir::String)
    test_dir = joinpath(TRIM_DIR, solver_name)
    main_jl = joinpath(test_dir, "main.jl")

    outname = joinpath(build_dir, solver_name)
    logfile = joinpath(LOG_DIR, "$(solver_name)_compile.log")

    compiled = open(logfile, "w") do log
        redirect_stdio(; stdout = log, stderr = log) do
            img = JuliaC.ImageRecipe(;
                output_type = "--output-exe",
                trim_mode = "safe",
                file = abspath(main_jl),
                project = abspath(test_dir),
                verbose = false,
            )
            try
                JuliaC.compile_products(img)
            catch err
                flush(log)
                is_known_trim_failure(err, solver_name, main_jl, read(logfile, String)) || rethrow()
                return false
            end

            link = JuliaC.LinkRecipe(; image_recipe = img, outname = outname)
            JuliaC.link_products(link)

            bundle = JuliaC.BundleRecipe(; link_recipe = link, output_dir = build_dir)
            JuliaC.bundle_products(bundle)
            return true
        end
    end
    compiled || return nothing

    exe_path = Sys.iswindows() ? "$outname.exe" : outname
    if !isfile(exe_path)
        bundled_path = joinpath(build_dir, "bin", basename(outname))
        Sys.iswindows() && (bundled_path *= ".exe")
        isfile(bundled_path) && (exe_path = bundled_path)
    end

    return exe_path
end

# For alpha=1, beta=2 and u0=[1,1], the exact solution is
# [exp(-t), 2exp(-t)-exp(-2t)]. The absolute budget covers the fixed-step
# Tsit5 interpolation error; adaptive solvers use tighter solve tolerances.
function valid_output(lines::Vector{String})
    length(lines) == 101 || return false
    for (i, line) in enumerate(lines)
        parts = split(line, ",")
        length(parts) == 3 || return false
        values = tryparse.(Float64, parts)
        any(isnothing, values) && return false
        t, u, v = something.(values)
        all(isfinite, (t, u, v)) || return false
        isapprox(t, (i - 1) / 10; atol = 1.0e-12, rtol = 0) || return false
        isapprox(u, exp(-t); atol = 1.0e-7, rtol = 1.0e-7) || return false
        isapprox(v, 2exp(-t) - exp(-2t); atol = 1.0e-7, rtol = 1.0e-7) || return false
    end
    return true
end

function validate_output(exe_path::String, solver_name::String, build_dir::String)
    outfile = joinpath(build_dir, "$(solver_name)_output.csv")
    run(`$(exe_path) $(outfile) 1.0 2.0`)
    lines = readlines(outfile)
    valid = valid_output(lines)
    @test valid
    return valid
end

include("validator_tests.jl")

# ── Test entry point ───────────────────────────────────────────────────

function run_trim_tests(solvers = SOLVER_ORDER)
    mkpath(LOG_DIR)
    for name in solvers
        cfg = SOLVER_CONFIGS[name]
        generate_test_project(name, cfg)
    end

    mktempdir() do top_build_dir
        @testset "Trim solvers" begin
            for name in solvers
                @testset "Trim: $(SOLVER_CONFIGS[name].display_name)" begin
                    build_dir = joinpath(top_build_dir, name)
                    mkpath(build_dir)

                    exe_path = compile_solver(name, build_dir)
                    trimmed = !isnothing(exe_path)
                    if trimmed
                        @test isfile(exe_path)
                        validate_output(exe_path, name, build_dir) || continue
                        if name == "tsit5"
                            # Overflow forces an unsuccessful solve. @main must propagate it.
                            failed_output = joinpath(build_dir, "failed_solve.csv")
                            process = run(ignorestatus(`$exe_path $failed_output -10000.0 2.0`))
                            @test process.exitcode == 1
                            @test !isfile(failed_output)
                        end
                    end
                    if name in KNOWN_BROKEN_SOLVERS
                        # A complete successful compile, run and validation must fail as an unexpected pass.
                        @test_broken trimmed
                    else
                        @test trimmed
                    end
                end
            end
        end
    end
    return
end

if get(ENV, "TRIM_VALIDATE_ONLY", "false") != "true"
    run_trim_tests(isempty(ARGS) ? SOLVER_ORDER : ARGS)
end
