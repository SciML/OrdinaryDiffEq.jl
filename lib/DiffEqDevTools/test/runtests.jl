using DiffEqDevTools
using SciMLTesting
using Test

const TEST_GROUP = get(ENV, "GROUP", "ALL")

function activate_qa_env()
    return activate_group_env(joinpath(@__DIR__, "qa"); parent = [dirname(@__DIR__), joinpath(@__DIR__, "..", "..", "..")])
end

if TEST_GROUP == "Core" || TEST_GROUP == "ALL"
    include("benchmark_rng_fixtures.jl")
    # write your own tests here
    @time @testset "Benchmark Tests" begin
        include("benchmark_tests.jl")
    end
    @time @testset "ODE AppxTrue Tests" begin
        include("ode_appxtrue_tests.jl")
    end
    @time @testset "Analyticless Convergence Tests" begin
        include("analyticless_convergence_tests.jl")
    end
    @time @testset "Analyticless Stochastic WP" begin
        include("analyticless_stochastic_wp.jl")
    end
    @time @testset "Sample Errors" begin
        include("sample_error_tests.jl")
    end
    @time @testset "Convergence retain_solutions" begin
        include("retain_solutions_tests.jl")
    end
    @time @testset "Stability Region Tests" begin
        include("stability_region_test.jl")
    end
    @time @testset "Plot Recipes" begin
        include("plotrecipes_tests.jl")
    end
    @time @testset "Plot Recipes (Nonlinearsolve WP-diagrams)" begin
        include("nonlinearsolve_wpdiagram_tests.jl")
    end
    @time @testset "Tagging" begin
        include("tagging_tests.jl")
    end
    @time @testset "Multiple Error Estimates" begin
        include("multi_error_tests.jl")
    end
    @time @testset "Best-of-Family Selection" begin
        include("wp_selection_tests.jl")
    end
    @time @testset "Timeout" begin
        include("timeout_tests.jl")
    end
    @time @testset "Autobenchmark Profiles & Reports" begin
        include("autobenchmark_tests.jl")
    end
    @time @testset "SDE Autobenchmark Profiles" begin
        include("sde_autobenchmark_tests.jl")
    end
    @time @testset "Report Persistence & Analysis" begin
        include("report_analysis_tests.jl")
    end
end

# Run QA tests LAST. `JET.test_package` re-evaluates this package's source into a
# virtual module, so every method the package defines on a generic function owned by
# another module is replaced by a copy bound to a module with no package extensions
# loaded. Anything that runs afterwards in the same process then exercises those
# copies instead of the real methods. `activate_qa_env()` also leaves the QA
# environment active, so the groups above must resolve before it runs.
if (TEST_GROUP == "QA" || TEST_GROUP == "ALL") && isempty(VERSION.prerelease)
    activate_qa_env()
    @time @testset "Aqua" begin
        include("qa/qa.jl")
    end
end
