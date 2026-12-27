using Pkg
using SciMLTesting
using SafeTestsets

const TEST_GROUP = get(ENV, "GROUP", "ALL")

function activate_gpu_env()
    Pkg.activate(joinpath(@__DIR__, "gpu"))
    return Pkg.instantiate()
end

# Run GPU tests
if TEST_GROUP == "GPU"
    activate_gpu_env()
    @time @safetestset "Autoswitch GPU" include("gpu/autoswitch.jl")
    @time @safetestset "Composite reinit! GPU" include("gpu/composite_reinit.jl")
    @time @safetestset "Sparse Jacobian prototype with GPU states" include("gpu/sparse_jacobian_prototype.jl")
end

# Run functional tests
if TEST_GROUP == "Core" || TEST_GROUP == "ALL"
    @time @safetestset "SciMLBase reexport" begin
        using OrdinaryDiffEqDefault, Test
        exported = (
            :ODEProblem, :ODEFunction, :SplitODEProblem, :solve, :init, :step!,
            :remake, :ReturnCode, :CallbackSet, :ContinuousCallback, :terminate!,
            :u_modified!, :add_tstop!, :get_du, :EnsembleProblem,
        )
        @test all(Base.isexported.(Ref(OrdinaryDiffEqDefault), exported))
        internal = (
            :build_solution, :isinplace, :has_jac, :AbstractODEProblem,
            :StandardODEProblem, :UJacobianWrapper, :LinearProblem,
            :ConvexOptimizationProblem,
        )
        @test !any(Base.isexported.(Ref(OrdinaryDiffEqDefault), internal))
    end
    @time @safetestset "Default Solver Tests" include("default_solver_tests.jl")
    @time @safetestset "Jacobian prototype storage" include("jac_prototype_tests.jl")
    @time @safetestset "Composite reinit!" include("composite_reinit.jl")
    @time @safetestset "Composite reinit! with ForwardDiff" include("composite_reinit_ad.jl")
    @time @safetestset "DefaultCache argument types" include("default_cache_argtypes.jl")
    @time @safetestset "Mass-matrix error checks" include("massmatrix_error_check.jl")
end

# Run QA tests (JET, Aqua)
if (TEST_GROUP == "QA" || TEST_GROUP == "ALL") && isempty(VERSION.prerelease)
    @time @safetestset "JET Tests" include("qa/jet.jl")
    @time @safetestset "Aqua" include("qa/qa.jl")
end
