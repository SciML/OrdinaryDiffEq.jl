using SafeTestsets
using Pkg
using SciMLTesting

const TEST_GROUP = get(ENV, "GROUP", "ALL")

function activate_sparse_env()
    Pkg.activate(joinpath(@__DIR__, "sparse"))
    Pkg.develop(PackageSpec(path = dirname(dirname(dirname(@__DIR__)))))
    return Pkg.instantiate()
end

function activate_modelingtoolkit_env()
    Pkg.activate(joinpath(@__DIR__, "modelingtoolkit"))
    Pkg.develop(PackageSpec(path = dirname(dirname(dirname(@__DIR__)))))
    return Pkg.instantiate()
end

function activate_qa_env()
    return activate_group_env(joinpath(@__DIR__, "qa"); parent = [dirname(@__DIR__), joinpath(@__DIR__, "..", "..", "..")])
end

# Run functional tests
if TEST_GROUP ∉ ("QA", "Sparse", "ModelingToolkit")
    @time @safetestset "DAE jacobian2W sparse" include("dae_jacobian2w_sparse_tests.jl")
    @time @safetestset "jacobian2W sparse" include("jacobian2w_sparse_tests.jl")
    @time @safetestset "prepare_user_sparsity mass matrix" include("prepare_user_sparsity_tests.jl")
    @time @safetestset "ScalarOperator mass matrix" include("scalar_operator_massmatrix_tests.jl")
    @time @safetestset "Operator mass matrix solve" include("operator_massmatrix_solve_tests.jl")
    @time @safetestset "nzval helpers" include("nzval_helpers_tests.jl")
    @time @safetestset "prepare_sparse_jac!" include("prepare_sparse_jac_tests.jl")
    @time @safetestset "OOP J_t Tracking" include("oop_jt_tracking_test.jl")
    @time @safetestset "Differentiation Trait Tests" include("differentiation_traits_tests.jl")
    @time @safetestset "Wrapped DAE chunk size" include("wrapped_dae_chunksize_tests.jl")
    @time @safetestset "Autodiff Error Tests" include("autodiff_error_tests.jl")
    @time @safetestset "No Jac Tests" include("nojac_tests.jl")
    @time @safetestset "FD Jacobian Direction" include("fd_direction_tests.jl")
    @time @safetestset "Stale W Linear Operator Tests" include("stale_w_linear_operator_tests.jl")
    @time @safetestset "Krylov warm_start default" include("warm_start_default_tests.jl")
    @time @safetestset "Krylov nf accounting" include("nf_accounting_tests.jl")
    @time @safetestset "Operator Jacobian staleness" include("operator_jac_staleness_tests.jl")
    @time @safetestset "Krylov linear tolerance" include("krylov_linear_tolerance_tests.jl")
    @time @safetestset "DAE Krylov preconditioners" include("dae_krylov_precs_tests.jl")
    @time @safetestset "DAE JVP operator" include("dae_jvp_operator_tests.jl")
end

# Run sparse tests (separate environment due to ComponentArrays dep conflicts)
if TEST_GROUP == "Sparse" || TEST_GROUP == "ALL"
    activate_sparse_env()
    @time @safetestset "Non-Full Diagonal Sparsity Tests" include("sparse/nonfulldiagonal_sparse_tests.jl")
end

# Run ModelingToolkit tests (separate environment due to heavy MTK dependency)
if TEST_GROUP == "ModelingToolkit" && isempty(VERSION.prerelease)
    activate_modelingtoolkit_env()
    @time @safetestset "Jacobian Tests" include("modelingtoolkit/jacobian_tests.jl")
end

# Run QA tests LAST. `JET.test_package` re-evaluates this package's source into a
# virtual module, so every method the package defines on a generic function owned by
# another module is replaced by a copy bound to a module with no package extensions
# loaded. Anything that runs afterwards in the same process then exercises those
# copies instead of the real methods. `activate_qa_env()` also leaves the QA
# environment active, so the groups above must resolve before it runs.
if TEST_GROUP ∉ ("Core", "Sparse", "ModelingToolkit") && isempty(VERSION.prerelease)
    activate_qa_env()
    @time @safetestset "JET Tests" include("qa/jet.jl")
    @time @safetestset "Aqua" include("qa/qa.jl")
    @time @safetestset "JVPCache allocation" include("qa/jvp_alloc_tests.jl")
end
