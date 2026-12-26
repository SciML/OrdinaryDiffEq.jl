"""
    ReactantLUFactorization

Internal linear solver used inside Reactant compilation. A plain LU factorization of the
(traced) iteration matrix followed by a triangular solve; both lower to StableHLO ops
(`enzymexla.linalg.lu`, `stablehlo.triangular_solve`) that `enzyme.batch` can vectorize.
`LinearSolve`'s default cache construction performs scalar indexing on traced arrays and is
bypassed entirely.
"""
struct ReactantLUFactorization end

LinearSolve.needs_concrete_A(::ReactantLUFactorization) = true

mutable struct ReactantLUCache{TF}
    A::Any
    b::Any
    u::Any
    p::Any
    F::TF
    alg::ReactantLUFactorization
end

_reactant_lu(A) = LinearAlgebra.lu(A; check = false)

function SciMLBase.init(
        prob::SciMLBase.LinearProblem, alg::ReactantLUFactorization; kwargs...
    )
    F = _reactant_lu(prob.A)
    return ReactantLUCache(prob.A, prob.b, prob.u0, prob.p, F, alg)
end

# Re-factorize `A` when given, solve, and copy into `linsolve.u` when provided so callers
# that read from the `linu` buffer directly (e.g. SDIRK error-estimate smoothing) see it.
function _dolinsolve(_alg, integrator, linsolve::ReactantLUCache, A, reltol)
    if !isnothing(A)
        linsolve.A = A
        linsolve.F = _reactant_lu(A)
    end
    sol = linsolve.F \ linsolve.b
    if linsolve.u isa AbstractArray
        copyto!(linsolve.u, sol)
    end
    return (; u = sol, retcode = SciMLBase.ReturnCode.Success)
end

"""
    reactant_jacobian!(J, f, x)

Fill `J` with the forward-mode Jacobian of the in-place function `f(du, u)` at `x`.
Implemented by the Reactant+Enzyme extension.
"""
function reactant_jacobian!(J, f, x)
    throw(
        ArgumentError(
            "differentiating inside Reactant compilation requires loading both Reactant and Enzyme"
        )
    )
end

"""
    reactant_tgrad!(y, dT, f, t)

Fill `dT` with `∂f(y, t)/∂t`. Implemented by the Reactant+Enzyme extension.
"""
function reactant_tgrad!(y, dT, f, t)
    throw(
        ArgumentError(
            "differentiating inside Reactant compilation requires loading both Reactant and Enzyme"
        )
    )
end

"""
    reactant_factorize!(linsolve, A)

Factorize `A` once inside the traced Newton loop so the per-iteration solves reuse it.
No-op for linear solvers other than the Reactant LU cache.
"""
function reactant_factorize!(linsolve::ReactantLUCache, A)
    linsolve.A = A
    linsolve.F = _reactant_lu(A)
    return nothing
end
reactant_factorize!(linsolve, A) = nothing
