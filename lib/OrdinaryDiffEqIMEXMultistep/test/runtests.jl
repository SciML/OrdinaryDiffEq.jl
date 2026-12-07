using SciMLTesting
using SafeTestsets

const TEST_GROUP = get(ENV, "GROUP", "ALL")

function activate_qa_env()
    return activate_group_env(joinpath(@__DIR__, "qa"); parent = [dirname(@__DIR__), joinpath(@__DIR__, "..", "..", "..")])
end

@time @safetestset "Discontinuity restart" include("imex_discontinuity_restart_tests.jl")
@time @safetestset "Tstop stage times" include("tstop_stage_time_tests.jl")

@time @safetestset "SciMLBase reexport" begin
    using OrdinaryDiffEqIMEXMultistep, Test
    exported = (
        :ODEProblem, :ODEFunction, :SplitODEProblem, :solve, :init, :step!,
        :remake, :ReturnCode, :CallbackSet, :ContinuousCallback, :terminate!,
        :u_modified!, :add_tstop!, :get_du, :EnsembleProblem,
    )
    @test all(Base.isexported.(Ref(OrdinaryDiffEqIMEXMultistep), exported))
    internal = (
        :build_solution, :isinplace, :has_jac, :AbstractODEProblem,
        :StandardODEProblem, :UJacobianWrapper, :LinearProblem,
        :ConvexOptimizationProblem,
    )
    @test !any(Base.isexported.(Ref(OrdinaryDiffEqIMEXMultistep), internal))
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
