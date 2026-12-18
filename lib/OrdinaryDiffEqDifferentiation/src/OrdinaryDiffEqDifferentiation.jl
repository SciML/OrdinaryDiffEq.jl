module OrdinaryDiffEqDifferentiation

import ADTypes
import ADTypes: AutoFiniteDiff, AutoForwardDiff, AbstractADType, AutoSparse

import ForwardDiff, FiniteDiff
import ForwardDiff.Dual
import LinearSolve
import LinearSolve: OperatorAssumptions, LinearVerbosity
import FunctionWrappersWrappers
import DiffEqBase

import LinearAlgebra
import LinearAlgebra: Bidiagonal, Diagonal, I, SymTridiagonal, Tridiagonal,
    UniformScaling, diagind, opnorm
import LinearAlgebra: LowerTriangular
import ArrayInterface

import StaticArraysCore: StaticArray, StaticMatrix

# `_vec`, `_unwrap_val`, `UDerivativeWrapper`, `UJacobianWrapper` are owned by
# SciMLBase (OrdinaryDiffEqCore/DiffEqBase only re-export them), so import them
# from the owner to satisfy `all_explicit_imports_via_owners`.
using SciMLBase: UJacobianWrapper, UDerivativeWrapper, _vec, _unwrap_val
import SciMLBase: SciMLBase, @set, DEIntegrator, ODEFunction, SplitFunction, DAEFunction, remake, solve!
import SciMLOperators: SciMLOperators, update_coefficients, update_coefficients!, MatrixOperator, AbstractSciMLOperator,
    islinear, isconstant, ScalarOperator
import SparseMatrixColorings: ConstantColoringAlgorithm, GreedyColoringAlgorithm, ColoringProblem,
    ncolors, column_colors, coloring, sparsity_pattern
import OrdinaryDiffEqCore
using OrdinaryDiffEqCore: OrdinaryDiffEqAlgorithm, OrdinaryDiffEqAdaptiveImplicitAlgorithm,
    DAEAlgorithm,
    OrdinaryDiffEqImplicitAlgorithm, CompositeAlgorithm,
    OrdinaryDiffEqExponentialAlgorithm,
    OrdinaryDiffEqAdaptiveExponentialAlgorithm,
    AbstractNLSolver, nlsolve_f, issplit,
    concrete_jac, unwrap_alg, OrdinaryDiffEqCache,
    isnewton,
    set_new_W!, set_W_γdt!, diffdir,
    get_W, isfirstcall, isfirststage, isJcurrent,
    get_new_W_γdt_cutoff, isWmethod, _current_alg,
    TryAgain,
    Divergence, constvalue, @SciMLMessage

import OrdinaryDiffEqCore: get_chunksize, resize_J_W!, alg_autodiff, get_fresh_jacobian

import ConstructionBase

import DifferentiationInterface as DI

using FastBroadcast: @..

using ConcreteStructs: @concrete

import DiffEqBase: OrdinaryDiffEqTag

# Functions for sparse array handling - will be overloaded by extension
# Default implementations return false/error for non-sparse types
is_sparse(::Any) = false
is_sparse_csc(::Any) = false

# Validates the sparse `J` against the sparsity `alg`'s detector finds in `f` (at `x`, with
# output `fx`), throwing a `DimensionMismatch` for an entry `J` does not store; `explicit`
# marks user-supplied storage. When the detector cannot trace `f` for automatically derived
# storage, `J` is instead filled from validated uncompressed derivatives and `true` is
# returned, so the caller must not overwrite it with a compressed computation. Overloaded by
# the extension.
check_pattern_stored(alg, f, fx, x, J, explicit) = false

# Allocate a Jacobian with `pattern`'s structure. A known pattern may hold stored zeros,
# which are structural entries the coloring decompresses into, but broadcasting drops them.
jac_from_pattern(::Type{T}, pattern) where {T} = convert.(T, pattern)

# Seeding a sparsity pattern from the mass matrix uses `findall`/`getindex`, which a
# SciMLOperator does not support. `convert` reads the operator's currently-cached array
# rather than re-evaluating it, which is what is wanted here: only the structural
# pattern matters, and this runs before `init`.
concrete_mass_matrix(mm) = mm
concrete_mass_matrix(mm::AbstractSciMLOperator) = convert(AbstractMatrix, mm)

"""
    has_mass_matrix(f)

Whether `f` is a function type that carries a `mass_matrix` field. `DAEFunction` is fully
implicit — its residual already contains the `du` coefficients — so it has none, and the
mass-matrix seeding below is skipped for it entirely: a DAE `jac_prototype` must already
be the complete pattern of `∂F/∂u + γ ∂F/∂(du)`.
"""
has_mass_matrix(f) = hasfield(typeof(f), :mass_matrix)

# These will error if called without the extension, but should never be called
# on non-sparse types due to the is_sparse checks
function nonzeros end
function spzeros end
function get_nzval end
function set_all_nzval! end

# Provide error messages if these are called without extension
nonzeros(A) = error("SparseArrays extension not loaded. Please load SparseArrays to use sparse matrix functionality.")
spzeros(args...) = error("SparseArrays extension not loaded. Please load SparseArrays to use sparse matrix functionality.")
get_nzval(A) = error("SparseArrays extension not loaded. Please load SparseArrays to use sparse matrix functionality.")
set_all_nzval!(A, val) = error("SparseArrays extension not loaded. Please load SparseArrays to use sparse matrix functionality.")

"""
    dae_W_placeholder(J)

A matrix with `J`'s type and structure to stand in for the DAE Newton matrix until its
first assembly, so that a `precs` called on it at linear-cache initialization can factor
it. Dense storage gets the identity. A `SparseMatrixCSC` gets a permutation matrix on a
structural perfect matching of its pattern, which prefers stored diagonal entries, so it
is the identity whenever the diagonal is stored (as it is for any SPD Newton matrix); it is
singular only when every matrix with that pattern is. Other sparse types get ones on their
pattern.
"""
dae_W_placeholder(J) = is_sparse(J) ? set_all_nzval!(copy(J), one(eltype(J))) :
    copyto!(similar(J), I)

# `fill!` on LinearAlgebra's banded structured matrices throws for nonzero
# values since the off-band entries are constrained to zero, so write the
# stored bands directly instead.
fill_stored!(A, v) = fill!(A, v)
fill_stored!(A::Diagonal, v) = (fill!(A.diag, v); A)
fill_stored!(A::Bidiagonal, v) = (fill!(A.dv, v); fill!(A.ev, v); A)
fill_stored!(A::Tridiagonal, v) = (fill!(A.dl, v); fill!(A.d, v); fill!(A.du, v); A)
fill_stored!(A::SymTridiagonal, v) = (fill!(A.dv, v); fill!(A.ev, v); A)

include("alg_utils.jl")
include("linsolve_utils.jl")
include("derivative_utils.jl")
include("derivative_wrappers.jl")
include("operators.jl")

# Documented solver-author extension API: the Jacobian/W-matrix and
# differentiation-config hooks that downstream OrdinaryDiffEq solver sublibraries
# build on. Codegen/perf internals are intentionally left non-public.
@static if VERSION >= v"1.11.0-DEV.469"
    eval(
        Expr(
            :public,
            :build_J_W, :build_grad_config, :build_jac_config, :build_uf,
            :calc_J, :calc_J!, :calc_tderivative, :calc_tderivative!,
            :calc_rosenbrock_differentiation, :calc_rosenbrock_differentiation!,
            :jacobian!, :jacobian2W!, :update_W!,
            :resize_grad_config!, :resize_jac_config!,
            :dolinsolve, :wrapprecs, :is_always_new, :islinearfunction, :issuccess_W,
            :drain_jvp_count!, :jvp_counter, :set_linear_reltol!,
            :ScaledResidualTolerance, :linear_residual_converged!
        )
    )
end

end
