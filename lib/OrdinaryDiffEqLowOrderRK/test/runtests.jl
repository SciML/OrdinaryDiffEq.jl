using SciMLTesting
using SafeTestsets

const TEST_GROUP = get(ENV, "GROUP", "ALL")

function activate_qa_env()
    return activate_group_env(joinpath(@__DIR__, "qa"); parent = [dirname(@__DIR__), joinpath(@__DIR__, "..", "..", "..")])
end

# Run functional tests
if TEST_GROUP == "Core" || TEST_GROUP == "ALL"
    @time @safetestset "Low Order ERK Convergence Tests" include("low_order_erk_convergence_tests.jl")
    @time @safetestset "Anas5 Tests" include("anas5_tests.jl")
    @time @safetestset "OwrenZen Tests" include("owrenzen_tests.jl")
    @time @safetestset "Euler SSP Tests" include("euler_ssp.jl")
    @time @safetestset "BS5 Truncated Step Interpolation" include("bs5_truncated_step_interpolation.jl")
end

# Run QA tests (AllocCheck, JET, Aqua)
# Allocation tests must run before JET because JET's static analysis
# invalidates compiled code and causes spurious runtime allocations.
if (TEST_GROUP == "QA" || TEST_GROUP == "ALL") && isempty(VERSION.prerelease)
    activate_qa_env()
    @time @safetestset "Allocation Tests" include("qa/allocation_tests.jl")
    @time @safetestset "JET Tests" include("qa/jet.jl")
    @time @safetestset "Aqua" include("qa/qa.jl")
end
