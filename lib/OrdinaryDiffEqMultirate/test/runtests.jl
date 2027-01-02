using SciMLTesting
using SafeTestsets

const TEST_GROUP = get(ENV, "GROUP", "ALL")

function activate_qa_env()
    return activate_group_env(joinpath(@__DIR__, "qa"); parent = [dirname(@__DIR__), joinpath(@__DIR__, "..", "..", "..")])
end

if TEST_GROUP == "Core" || TEST_GROUP == "ALL"
    @time @safetestset "Algorithm Utility Tests" include("alg_utils_tests.jl")
    @time @safetestset "MREEF Tests" include("mreef_tests.jl")
    @time @safetestset "MRAB Tests" include("mrab_tests.jl")
    @time @safetestset "MRI-GARK Tests" include("mri_gark_tests.jl")
    @time @safetestset "MIS Tests" include("mis_tests.jl")
end

# Run QA tests (AllocCheck) - skip on pre-release Julia
# Allocation tests must run before JET because JET's static analysis
# invalidates compiled code and causes spurious runtime allocations.
if (TEST_GROUP == "QA" || TEST_GROUP == "ALL") && isempty(VERSION.prerelease)
    activate_qa_env()
    @time @safetestset "Allocation Tests" include("qa/allocation_tests.jl")
end
