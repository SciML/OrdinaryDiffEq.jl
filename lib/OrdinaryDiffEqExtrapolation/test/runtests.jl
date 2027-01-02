using SciMLTesting
using SafeTestsets

const TEST_GROUP = get(ENV, "GROUP", "ALL")

function activate_qa_env()
    return activate_group_env(joinpath(@__DIR__, "qa"); parent = [dirname(@__DIR__), joinpath(@__DIR__, "..", "..", "..")])
end

# Run functional tests
if TEST_GROUP == "Core" || TEST_GROUP == "ALL"
    @time @safetestset "SciMLBase reexport" begin
        using OrdinaryDiffEqExtrapolation, Test
        exported = (
            :ODEProblem, :ODEFunction, :SplitODEProblem, :solve, :init, :step!,
            :remake, :ReturnCode, :CallbackSet, :ContinuousCallback, :terminate!,
            :u_modified!, :add_tstop!, :get_du, :EnsembleProblem,
        )
        @test all(Base.isexported.(Ref(OrdinaryDiffEqExtrapolation), exported))
        internal = (
            :build_solution, :isinplace, :has_jac, :AbstractODEProblem,
            :StandardODEProblem, :UJacobianWrapper, :LinearProblem,
            :ConvexOptimizationProblem,
        )
        @test !any(Base.isexported.(Ref(OrdinaryDiffEqExtrapolation), internal))
    end
    @time @safetestset "Extrapolation Utility Tests" include("utils_tests.jl")
    @time @safetestset "Implicit Euler Extrapolation Keywords" include("implicit_euler_keywords_tests.jl")
    @time @safetestset "Extrapolation Tests" include("ode_extrapolation_tests.jl")
    @time @safetestset "Extrapolation In-place Consistency Tests" include("extrapolation_inplace_consistency_tests.jl")
    @time @safetestset "Extrapolation Time Reversal Tests" include("extrapolation_time_reversal_tests.jl")
    @time @safetestset "Threading Linear Solver Tests" include("threading_linsolve_tests.jl")
end

if TEST_GROUP == "Multithreading"
    @time @safetestset "Multithreaded Extrapolation Tests" include("multithreading/ode_extrapolation_tests.jl")
end

# Run QA tests (AllocCheck, JET, Aqua) - skip on pre-release Julia
# Allocation tests must run before JET because JET's static analysis
# invalidates compiled code and causes spurious runtime allocations.
if (TEST_GROUP == "QA" || TEST_GROUP == "ALL") && isempty(VERSION.prerelease)
    activate_qa_env()
    @time @safetestset "Allocation Tests" include("qa/allocation_tests.jl")
    @time @safetestset "JET Tests" include("qa/jet.jl")
    @time @safetestset "Aqua" include("qa/qa.jl")
end
