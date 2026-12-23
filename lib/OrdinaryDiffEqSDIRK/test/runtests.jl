using SciMLTesting
using SafeTestsets

const TEST_GROUP = get(ENV, "GROUP", "ALL")
const RUN_ALL = TEST_GROUP in ("ALL", "All")

function activate_qa_env()
    return activate_group_env(joinpath(@__DIR__, "qa"); parent = [dirname(@__DIR__), joinpath(@__DIR__, "..", "..", "..")])
end

if TEST_GROUP == "Core" || RUN_ALL
    @time @safetestset "Tableau consistency" include("tableau_consistency_tests.jl")
    @time @safetestset "Stage predictors" include("predictor_tests.jl")
    @time @safetestset "Convergence" include("sdirk_convergence_tests.jl")
    @time @safetestset "First iterate rate" include("first_iterate_rate_tests.jl")
    @time @safetestset "DAE tests" include("dae_esdirk_test.jl")
end

# Run QA tests (AllocCheck, JET, Aqua) - skip on pre-release Julia
# Allocation tests must run before JET because JET's static analysis
# invalidates compiled code and causes spurious runtime allocations.
if (TEST_GROUP == "QA" || RUN_ALL) && isempty(VERSION.prerelease)
    activate_qa_env()
    @time @safetestset "Allocation Tests" include("qa/allocation_tests.jl")
    @time @safetestset "Quality Assurance" include("qa/qa.jl")
    @time @safetestset "JET" include("qa/jet.jl")
end
