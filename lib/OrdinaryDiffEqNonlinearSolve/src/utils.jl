# Get mass_matrix from function, defaulting to I if field doesn't exist
# This allows nlsolver to work with DiscreteFunction which lacks mass_matrix
get_mass_matrix(f) = hasproperty(f, :mass_matrix) ? f.mass_matrix : I

# Not every `AbstractSciMLFunction` has an `nlstep_data` field: a `DynamicalODEFunction`
# has none, so reading it outright threw before the first step. Mirrors the field check
# `get_mass_matrix` already uses for `DiscreteFunction`; it constant-folds on a concrete
# `f`, so the branch selecting `prob` stays resolved at compile time.
get_nlstep_data(f) = hasfield(typeof(f), :nlstep_data) ? f.nlstep_data : nothing

# Map a flat linear-solve result back onto the state container. Delegates to
# ArrayInterface.restructure (which preserves ArrayPartition / other wrappers that
# plain reshape collapses); Number states need a convert because restructure
# relies on `similar`.
@inline _restructure_state(template, x) = ArrayInterface.restructure(template, x)
@inline _restructure_state(template::Number, x) = oftype(template, x)

get_status(nlsolver::AbstractNLSolver) = nlsolver.status

get_new_W_γdt_cutoff(nlsolver::AbstractNLSolver) = nlsolver.cache.new_W_γdt_cutoff
# handle FIRK
get_new_W_γdt_cutoff(alg::NewtonAlgorithm) = alg.new_W_γdt_cutoff

"""
    nlsolvefail(nlsolver::AbstractNLSolver) -> Bool
    nlsolvefail(status::NLStatus) -> Bool

Return whether a nonlinear solve failed.

# Arguments

  - `nlsolver`: a nonlinear solver whose current outcome is stored in its `status`
    property.
  - `status`: an [`OrdinaryDiffEqCore.NLStatus`](@ref) to classify directly.

# Returns

`true` for a non-positive status (`SlowConvergence`, `VerySlowConvergence`, or
`Divergence`) and `false` for `Convergence` or `FastConvergence`. Sibling solver
packages use this predicate after [`nlsolve!`](@ref) to decide whether to abandon
the current integrator step.
"""
nlsolvefail(nlsolver::AbstractNLSolver) = nlsolvefail(get_status(nlsolver))
nlsolvefail(status::NLStatus) = Int8(status) <= 0

relax(nlsolver::AbstractNLSolver) = relax(nlsolver.alg)
relax(alg::NLNewton) = alg.relax
relax(_) = 0 // 1

const JacobianReuseCache = Union{NLNewtonCache, NLNewtonConstantCache, NonlinearSolveCache}

isnewton(nlsolver::AbstractNLSolver) = isnewton(nlsolver.cache)
isnewton(::AbstractNLSolverCache) = false
isnewton(::Union{NLNewtonCache, NLNewtonConstantCache}) = true
# With a `W` of its own the cache takes part in the integrator's `W`-reuse policy; without one
# the inner solver owns the Jacobian.
isnewton(cache::NonlinearSolveCache) = cache.W !== nothing
OrdinaryDiffEqDifferentiation._uses_stage_jac_time(
    ::Union{NLNewtonCache, NLNewtonConstantCache, NonlinearSolveCache}
) = true
OrdinaryDiffEqDifferentiation._uses_dae_stage_jac_time(::NonlinearSolveCache) = true

"""
    can_smooth_est(nlsolver::AbstractNLSolver) -> Bool

Return whether `nlsolver` can reuse its current `W` linear solve for an implicit
method's smoothed error estimate.

This capability query does not expose the nonlinear solver's cache or
factorization representation. A solver-author caller must use the ordinary
embedded estimate when this function returns `false`.
"""
can_smooth_est(nlsolver::AbstractNLSolver) = can_smooth_est(nlsolver.cache)
can_smooth_est(cache::AbstractNLSolverCache) = isnewton(cache)
can_smooth_est(cache::NonlinearSolveCache) = cache.linsolve !== nothing || cache.W isa Ref

is_always_new(nlsolver::AbstractNLSolver) = is_always_new(nlsolver.alg)
check_div(nlsolver::AbstractNLSolver) = check_div(nlsolver.alg)
check_div(alg) = isdefined(alg, :check_div) ? alg.check_div : true

isJcurrent(nlsolver::AbstractNLSolver, integrator) = integrator.t == nlsolver.cache.J_t
isfirstcall(nlsolver::AbstractNLSolver) = nlsolver.cache.firstcall
isfirststage(nlsolver::AbstractNLSolver) = nlsolver.cache.firststage
setfirststage!(nlsolver::AbstractNLSolver, val::Bool) = setfirststage!(nlsolver.cache, val)
function setfirststage!(nlcache::JacobianReuseCache, val::Bool)
    nlcache.firststage = val
    return
end
setfirststage!(::Any, val::Bool) = nothing
"""
    markfirststage!(nlsolver::AbstractNLSolver) -> Nothing

Mark `nlsolver` as being on the first implicit stage of the current integrator
step.

This mutates the solver's stage state when its algorithm tracks one and is a
no-op otherwise. Predictor and `W`-reuse logic may query the marker through
[`OrdinaryDiffEqCore.isfirststage`](@ref). The marker is cleared by
[`nlsolve!`](@ref)'s postamble after a solve.
"""
function markfirststage!(nlsolver::AbstractNLSolver)
    setfirststage!(nlsolver, true)
    return nothing
end

"""
    refactorize_next_solve!(nlsolver::AbstractNLSolver) -> Nothing

Request a new `W` factorization on the next nonlinear solve. Call this when a
stage coefficient changes or a failed step invalidates a cached factorization.
Built-in solvers that cache `W` keep this request separate from the outcome of
the previous solve and clear it after refreshing `W`.

The fallback is a no-op. Custom solvers that reuse a factorization can
specialize this hook to invalidate their own cache.
"""
refactorize_next_solve!(::AbstractNLSolver) = nothing

function refactorize_next_solve!(nlsolver::NLSolver)
    isnewton(nlsolver) && (nlsolver.refactorize_W = true)
    return nothing
end

getnfails(_) = 0
getnfails(nlsolver::AbstractNLSolver) = nlsolver.nfails

set_new_W!(nlsolver::AbstractNLSolver, val::Bool)::Bool = set_new_W!(nlsolver.cache, val)
set_new_W!(nlcache::JacobianReuseCache, val::Bool)::Bool = nlcache.new_W = val
get_new_W!(nlsolver::AbstractNLSolver)::Bool = get_new_W!(nlsolver.cache)
get_new_W!(nlcache::JacobianReuseCache)::Bool = nlcache.new_W
get_new_W!(::AbstractNLSolverCache)::Bool = true

get_W(nlsolver::AbstractNLSolver) = get_W(nlsolver.cache)
get_W(nlcache::Union{NLNewtonCache, NLNewtonConstantCache}) = nlcache.W
function get_W(nlcache::NonlinearSolveCache)
    (; W, linsolve) = nlcache
    W isa Ref || return W
    return linsolve === nothing ? W[] : InnerFactorization(linsolve)
end

# `W` as factorized by the inner solver, so that `get_W(nlsolver) \ b` does not factorize it
# a second time.
struct InnerFactorization{C}
    linsolve::C
end
function Base.:\(W::InnerFactorization, b)
    W.linsolve.b = b
    return copy(solve!(W.linsolve).u)
end

set_W_γdt!(nlsolver::AbstractNLSolver, W_γdt) = set_W_γdt!(nlsolver.cache, W_γdt)
function set_W_γdt!(nlcache::JacobianReuseCache, W_γdt)
    nlcache.W_γdt = W_γdt
    return W_γdt
end

du_cache(nlsolver::AbstractNLSolver) = du_cache(nlsolver.cache)
du_cache(::AbstractNLSolverCache) = nothing
du_cache(nlcache::Union{NLFunctionalCache, NLAndersonCache, NLNewtonCache}) = (nlcache.k,)

"""
    du_alias_or_new(nlsolver::AbstractNLSolver, rate_prototype)

Return a derivative buffer compatible with `rate_prototype`.

# Arguments

  - `nlsolver`: the nonlinear solver that may already own a reusable derivative
    workspace.
  - `rate_prototype`: the integrator's derivative prototype and the template for
    a newly allocated buffer.

# Returns

The solver-owned derivative workspace when one is available; otherwise
`zero(rate_prototype)`. The returned object is mutable solver workspace when it
aliases an existing buffer, so callers may use it while constructing their
integrator cache but must not retain it beyond the nonlinear solver's lifetime.
"""
function du_alias_or_new(nlsolver::AbstractNLSolver, rate_prototype)
    _du_cache = du_cache(nlsolver)
    return if _du_cache === nothing
        zero(rate_prototype)
    else
        first(_du_cache)
    end
end

mutable struct DAEResidualJacobianWrapper{
        isAD, F, pType, duType, uType, alphaType,
        gammaType,
        tmpType, uprevType, tType,
    } <: Function
    f::F
    p::pType
    tmp_du::duType
    tmp_u::uType
    α::alphaType
    invγdt::gammaType
    tmp::tmpType
    uprev::uprevType
    t::tType
    function DAEResidualJacobianWrapper(alg, f::F, p, α, invγdt, tmp, uprev, t) where {F}
        ad = ADTypes.dense_ad(alg_autodiff(alg))
        isautodiff = ad isa AutoForwardDiff
        if isautodiff
            tmp_du = DiffCache(uprev)
            tmp_u = DiffCache(uprev)
        else
            tmp_du = similar(uprev)
            tmp_u = similar(uprev)
        end
        return new{
            isautodiff, typeof(f), typeof(p), typeof(tmp_du), typeof(tmp_u), typeof(α),
            typeof(invγdt), typeof(tmp), typeof(uprev), typeof(t),
        }(
            f, p, tmp_du, tmp_u, α,
            invγdt, tmp, uprev, t
        )
    end
end

function ConstructionBase.setproperties(wrap::DAEResidualJacobianWrapper, patch::NamedTuple)
    for key in keys(patch)
        setproperty!(wrap, key, patch[key])
    end
    return wrap
end

is_autodiff(m::DAEResidualJacobianWrapper{isAD}) where {isAD} = isAD

function (m::DAEResidualJacobianWrapper)(out, x)
    if is_autodiff(m)
        tmp_du = get_tmp(m.tmp_du, x)
        tmp_u = get_tmp(m.tmp_u, x)
    else
        tmp_du = m.tmp_du
        tmp_u = m.tmp_u
    end
    @. tmp_du = (m.α * x + m.tmp) * m.invγdt
    @. tmp_u = x + m.uprev
    return m.f(out, tmp_du, tmp_u, m.p, m.t)
end

mutable struct DAEResidualDerivativeWrapper{
        F, pType, alphaType, gammaType, tmpType,
        uprevType, tType,
    }
    f::F
    p::pType
    α::alphaType
    invγdt::gammaType
    tmp::tmpType
    uprev::uprevType
    t::tType
end

function (m::DAEResidualDerivativeWrapper)(x)
    tmp_du = (m.α * x + m.tmp) * m.invγdt
    tmp_u = x + m.uprev
    return m.f(tmp_du, tmp_u, m.p, m.t)
end

SciMLBase.has_jac(f::DAEResidualJacobianWrapper) = SciMLBase.has_jac(f.f)
SciMLBase.has_Wfact(f::DAEResidualJacobianWrapper) = SciMLBase.has_Wfact(f.f)
SciMLBase.has_Wfact_t(f::DAEResidualJacobianWrapper) = SciMLBase.has_Wfact_t(f.f)

SciMLBase.has_jac(f::DAEResidualDerivativeWrapper) = SciMLBase.has_jac(f.f)
SciMLBase.has_Wfact(f::DAEResidualDerivativeWrapper) = SciMLBase.has_Wfact(f.f)
SciMLBase.has_Wfact_t(f::DAEResidualDerivativeWrapper) = SciMLBase.has_Wfact_t(f.f)

# Wrappers for computing separated DAE Jacobians: dF/du and dF/d(du).
# These pass the differentiation variable directly to f, so ForwardDiff
# handles mixed Float64/Dual arithmetic natively. No DiffCache needed.

@inline _match_eltype(fixed, x) = eltype(fixed) === eltype(x) ? fixed : eltype(x).(fixed)

# IIP: varies u only, du held fixed → Jacobian is dF/du
# IIP: differentiates combined stage residual F(z) = f((α*z+tmp)*invγdt, z+uprev)
# without DiffCache/ReinterpretArray so methods typed on `Vector{T}` work under ForwardDiff.
mutable struct DAEJacobianCombinedWrapper{F, pType, alphaType, gammaType, tmpType, uprevType, tType} <: Function
    f::F
    p::pType
    α::alphaType
    invγdt::gammaType
    tmp::tmpType
    uprev::uprevType
    t::tType
end

function (m::DAEJacobianCombinedWrapper)(out, x)
    tmp_du = (m.α .* x .+ m.tmp) .* m.invγdt
    tmp_u = x .+ m.uprev
    return m.f(out, _match_eltype(tmp_du, tmp_u), tmp_u, m.p, m.t)
end

SciMLBase.has_jac(::DAEJacobianCombinedWrapper) = false
SciMLBase.has_Wfact(::DAEJacobianCombinedWrapper) = false
SciMLBase.has_Wfact_t(::DAEJacobianCombinedWrapper) = false

mutable struct DAEJacobianUWrapper{F, pType, duType, tType} <: Function
    f::F
    p::pType
    du_fixed::duType
    t::tType
end

function (m::DAEJacobianUWrapper)(out, u)
    return m.f(out, _match_eltype(m.du_fixed, u), u, m.p, m.t)
end

# IIP: varies du (scaled by `cj`) only, u held fixed → Jacobian is `cj * dF/d(du)`
mutable struct DAEJacobianDuWrapper{F, pType, uType, tType, cType} <: Function
    f::F
    p::pType
    u_fixed::uType
    t::tType
    cj::cType
end
function DAEJacobianDuWrapper(f, p, u_fixed, t)
    return DAEJacobianDuWrapper(f, p, u_fixed, t, one(inv(oneunit(t))))
end

function (m::DAEJacobianDuWrapper)(out, w)
    du = isone(m.cj) ? w : _cj_for_state(m.cj, w) .* w
    return m.f(out, du, _match_eltype(m.u_fixed, du), m.p, m.t)
end

# OOP: varies u only → Jacobian is dF/du
mutable struct DAEJacobianUDerivativeWrapper{F, pType, duType, tType}
    f::F
    p::pType
    du_fixed::duType
    t::tType
end

(m::DAEJacobianUDerivativeWrapper)(u) = m.f(_match_eltype(m.du_fixed, u), u, m.p, m.t)

# OOP: varies du (scaled by `cj`) only → Jacobian is `cj * dF/d(du)`
mutable struct DAEJacobianDuDerivativeWrapper{F, pType, uType, tType, cType}
    f::F
    p::pType
    u_fixed::uType
    t::tType
    cj::cType
end
function DAEJacobianDuDerivativeWrapper(f, p, u_fixed, t)
    return DAEJacobianDuDerivativeWrapper(f, p, u_fixed, t, one(inv(oneunit(t))))
end

function (m::DAEJacobianDuDerivativeWrapper)(w)
    du = isone(m.cj) ? w : _cj_for_state(m.cj, w) .* w
    return m.f(du, _match_eltype(m.u_fixed, du), m.p, m.t)
end

SciMLBase.has_jac(::DAEJacobianUWrapper) = false
SciMLBase.has_jac(::DAEJacobianDuWrapper) = false
SciMLBase.has_jac(::DAEJacobianUDerivativeWrapper) = false
SciMLBase.has_jac(::DAEJacobianDuDerivativeWrapper) = false
SciMLBase.has_Wfact(::DAEJacobianUWrapper) = false
SciMLBase.has_Wfact(::DAEJacobianDuWrapper) = false
SciMLBase.has_Wfact_t(::DAEJacobianUWrapper) = false
SciMLBase.has_Wfact_t(::DAEJacobianDuWrapper) = false

# Cache structs bundling DAE-specific separated Jacobian state
struct DAEJacobiansCache{JduType, ufuType, ufduType, jcuType, jcduType, algType, CjType}
    J_du::JduType
    uf_u::ufuType
    uf_du::ufduType
    jac_config_u::jcuType
    jac_config_du::jcduType
    # The algorithm that supplies the backend
    jac_alg::algType
    J_cj::CjType
end

struct DAEJacobiansConstantCache{JduType, ufuType, ufduType, CjType}
    J_du::JduType
    uf_u::ufuType
    uf_du::ufduType
    J_cj::CjType
end

# `J_u` and `J_du` are stored in `J`'s sparsity pattern (the union of dF/du and dF/d(du)),
# and sparse AD decompresses only into the exact pattern it colored, so the separated
# configs must color `J`'s pattern rather than detect their own. That is only sound if `J`
# stores every entry of the pattern. A known pattern is checked against `J` here (stored
# zeros included); it needs no tracing. A tracer is not run here, where no real `(t, u, du)`
# exists: `_calc_J_dae!` checks it at every fresh Jacobian evaluation instead.
function with_jac_sparsity(alg, J, uf_u, uf_du, du1, u)
    ad = alg_autodiff(alg)
    (ad isa ADTypes.AutoSparse && J isa SparseMatrixCSC) || return alg
    # Coloring `J`'s fixed pattern is only safe with the refresh check that
    # OrdinaryDiffEqDifferentiation applies; an older release keeps the separated configs
    # detecting their own patterns.
    isdefined(OrdinaryDiffEqDifferentiation, :check_pattern_stored) || return alg
    detector = ADTypes.sparsity_detector(ad)
    if detector isa ADTypes.KnownJacobianSparsityDetector
        stored(A) = zip(findnz(A)[1], findnz(A)[2])
        stored_J = Set(stored(J))
        for (wrapper, x) in ((uf_u, zero(u)), (uf_du, zero(u)))
            detected = sparse(ADTypes.jacobian_sparsity(wrapper, du1, x, detector))
            issubset(stored(detected), stored_J) || throw(
                DimensionMismatch(
                    "The Jacobian storage does not hold every entry of the known sparsity \
                    pattern (stored zeros included), so the DAE Jacobians cannot be \
                    decompressed into it. Make `jac_prototype` cover the sparsity pattern, \
                    or update OrdinaryDiffEqDifferentiation."
                )
            )
        end
    end
    autodiff = ADTypes.AutoSparse(
        ADTypes.dense_ad(ad);
        sparsity_detector = ADTypes.KnownJacobianSparsityDetector(J),
        coloring_algorithm = ADTypes.coloring_algorithm(ad)
    )
    return remake(alg; autodiff)
end

# Only Newton has an outer correction loop. LinearSolve checks the numeric
# factorization on every shift and preserves any explicit refinement count.
_newton_lhl(linsolve) = linsolve
@static if isdefined(LinearSolve, :lhl_for_newton)
    _newton_lhl(linsolve::LinearSolve.LHLFactorization) = LinearSolve.lhl_for_newton(linsolve)
end

function _nlalg_with_linsolve(inner_alg, linsolve)
    !hasfield(typeof(inner_alg), :descent) && return inner_alg
    descent = inner_alg.descent
    !hasfield(typeof(descent), :linsolve) && return inner_alg
    if descent.linsolve !== nothing
        linsolve = descent.linsolve
    end
    if descent isa NonlinearSolveBase.NewtonDescent
        linsolve = _newton_lhl(linsolve)
    end
    linsolve === descent.linsolve && return inner_alg
    return remake(inner_alg; descent = remake(descent; linsolve))
end

# Whether an inner solver can work from the Jacobian of an earlier stage. One that never
# differentiates, as `DFSane`, has no use for it. Newton only converges more slowly with it, but
# a line search, a trust region or a damped descent judges its step by the Jacobian and can
# stall on an old one. One that does not say what it does keeps its own Jacobian.
#
# Written out, because the compiler has to see the answer: it decides the type of the cache.
function takes_stale_jacobian(inner_alg)
    return hasproperty(inner_alg, :autodiff) && hasproperty(inner_alg, :descent) &&
        hasproperty(inner_alg, :linesearch) && hasproperty(inner_alg, :trustregion) &&
        inner_alg.descent isa NonlinearSolveBase.NewtonDescent &&
        inner_alg.linesearch === missing && inner_alg.trustregion === missing
end

# The out-of-place stage problem, with the matrix in `W_ref` as its Jacobian if there is one.
function oop_stage_problem(nlf, z, p, W_ref)
    jac = W_ref === nothing ? (;) : (; jac = WReuseJac(W_ref), jac_prototype = W_ref[])
    return NonlinearProblem(
        NonlinearFunction{false, SciMLBase.FullSpecialize}(nlf; jac...), z, p
    )
end

# The linear solver of the inner descent, `nothing` when unset or when it has none.
function descent_linsolve(inner_alg)
    descent = hasproperty(inner_alg, :descent) ? inner_alg.descent : nothing
    return hasproperty(descent, :linsolve) ? descent.linsolve : nothing
end

# The backend an inner solver differentiates with, `nothing` when unset or when it does not
# differentiate, as `DFSane`.
inner_autodiff(inner_alg) = hasproperty(inner_alg, :autodiff) ? inner_alg.autodiff : nothing

# `alg` with the backend of the inner solver, or `alg` itself when it has that backend already,
# because it has been prepared for `f`.
with_inner_autodiff(alg, nlalg) = alg
function with_inner_autodiff(alg, nlalg::NonlinearSolveAlg)
    outer, inner = alg_autodiff(alg), inner_autodiff(nlalg.alg)
    inner === nothing && return alg
    if outer isa ADTypes.AutoSparse
        inner_dense = ADTypes.dense_ad(inner)
        inner_dense == ADTypes.dense_ad(outer) && return alg
        autodiff = ConstructionBase.setproperties(outer, (; dense_ad = inner_dense))
    else
        inner == outer && return alg
        autodiff = inner
    end
    return remake(alg; autodiff)
end

# Analytic jacobian that copies the reused ODE `W` into the inner solver's own buffer each
# evaluation, so its factorization refreshes when the ODE rewrites `W`. A bare operator
# `jac_prototype` aliasing `W` would instead leave that factorization stale (its
# `update_coefficients!` is a no-op), silently converging the inner Newton on an out-of-date
# factorization.
struct WReuseJac{W} <: Function
    W::Base.RefValue{W}
end
(j::WReuseJac)(z, p) = j.W[]
SciMLBase.isinplace(::WReuseJac, nargs, fname, iip) = iip
function _copy_W!(J_out, W)
    if W isa WOperator
        M = W.mass_matrix
        J = is_split_W(W) ? W.J : (W.J isa MatrixOperator ? W.J.A : nothing)
        if !(M isa AbstractSciMLOperator)
            if M isa AbstractArray && eltype(M) <: Unsigned && J isa AbstractMatrix
                neg_invγ = -inv(W.gamma)
                if J_out isa Matrix
                    J_out .= muladd.(M, neg_invγ, J)
                else
                    copyto!(J_out, muladd.(M, neg_invγ, J))
                end
                return J_out
            elseif is_split_W(W) || (
                    J isa Matrix && J_out isa Matrix && (
                        M isa UniformScaling || M isa LinearAlgebra.Diagonal ||
                            (M isa AbstractArray && IndexStyle(M) === IndexLinear())
                    )
                )
                # `concretize` would either allocate or return an un-updated matrix.
                jacobian2W!(J_out, M, W.gamma, J)
                return J_out
            end
        end
    end
    copyto!(J_out, W isa AbstractSciMLOperator ? concretize(W) : W)
    return J_out
end

"""
    update_linsolve_W!(nlsolver)

Point `nlsolver.cache.linsolve.A` at the current `W`: `NLNewton` solves with `W` itself,
while `NonlinearSolveAlg` solves with a concrete copy (materializing `WOperator`s).
Setting `A` triggers refactorization.
"""
function update_linsolve_W!(nlsolver)
    (; W, linsolve) = nlsolver.cache
    W_val = W isa Ref ? W[] : W
    linsolve.A = linsolve.A === W_val ? W_val : _copy_W!(linsolve.A, W_val)
    return nothing
end

function (j::WReuseJac)(J_out, z, p)
    return _copy_W!(J_out, j.W[])
end

# The reused ODE `W` as the jacobian for the inner NonlinearSolve: a matrix-free `WOperator`
# passed through as an operator `jac_prototype` (applied via `mul!`, Krylov); a concrete W
# (or an operator `W` whose linear solver factorizes a matrix) reused via an analytic
# `WReuseJac`. Used at build time and after `resize!` so the inner `NonlinearFunction`'s
# concrete type is preserved.
# Termination mode for the inner solve. The tolerances above are zero, so no criterion can
# ever fire — the integrator decides convergence. NonlinearSolve's default
# (`AbsNormSafeBestTerminationMode`) would nonetheless run its full per-iteration bookkeeping:
# best-objective tracking with a state copy, a circular objective trace, and — because it
# defaults to `max_stalled_steps = 32` — a state-difference buffer and a second norm. All of it
# is dead weight here, so ask for the plain absolute-norm mode instead.
_inner_termination() = NonlinearSolveBase.AbsNormTerminationMode(Base.Fix1(maximum, abs))

# Tolerances for the inner NonlinearSolve. `nlsolve!` drives that cache one `step!` at a time
# and decides convergence itself with the integrator's weighted `κ`/`η` test, exactly as it does
# for `NLNewton`, so the inner solver must never terminate on its own first: its default is an
# absolute residual bound unrelated to the integrator's tolerances, and the residual carries a
# `1/(γ·dt)` factor, so once `dt` grows it is met immediately — after which `step!` becomes a
# no-op, every later outer iteration sees a zero increment, and the outer test reads that as a
# perfect solve and accepts an unconverged stage.
#
# Zeroing `abstol`/`reltol` disables that criterion, but those same values are forwarded to the
# descent's linear solver, where zero is an unreachable target that costs an iterative (Krylov)
# solve its Newton-direction accuracy. `linsolve_kwargs` is splatted after them, so it restores
# a usable relative tolerance for the linear solve alone. The absolute one stays zero: the right
# hand side is the stage residual, which vanishes at the root, and a Krylov solve that starts
# below its absolute tolerance returns a zero increment on a stage that is not solved yet.
_inner_lintol(::Type{T}) where {T} = eps(real(one(T)))^(4 // 5)

"""
    set_inner_linear_reltol!(nlcache, integrator, γΔt = nothing)

Point the inner solver's iterative linear solve at the integrator's relative tolerance,
the way `dolinsolve` does for `NLNewton`, keeping the linear `abstol` at zero.

The `linsolve_kwargs` tolerance above is a fixed `eps^(4//5)`, so a Krylov descent solve
runs to ~1e-13 however loose the integrator is — at `reltol = 1e-3` that is ten orders
tighter than the step can use, and it is paid in Jacobian-vector products. A vector `reltol`
or `nlstep_data` problem keeps `eps(T)`. On a fixed-step run with scalar `reltol`, the
relative tolerance is scaled purely from the component tolerance spread and residual scale,
`clamp(min_i(tol_i) / max(max_i(tol_i), |γΔt| * maxabs(fu)), eps(T), reltol)`, so
uniform-scale runs avoid over-solving to machine precision while multi-scale runs tighten to
`eps(T)` without setting a nonzero linear `abstol`.
Direct factorizations and `DefaultLinearSolver` return early with no tolerance update: the
default inner solver has no weight preconditioner, so loosening its relative tolerance drops
small components next to large ones.
"""
function _tol_extrema(r::T, abstol::Real, uprev::Number) where {T}
    ti = muladd(r, convert(T, abs(uprev)), convert(T, abs(abstol)))
    return ti, ti
end

function _tol_extrema(r::T, abstol::Real, uprev) where {T}
    a = convert(T, abs(abstol))
    u_min, u_max = extrema(abs, uprev)
    return muladd(r, convert(T, u_min), a), muladd(r, convert(T, u_max), a)
end

function _tol_extrema(r::T, abstol::AbstractArray, uprev) where {T}
    return mapreduce(
        (ai, ui) -> begin
            ti = muladd(r, convert(T, abs(ui)), convert(T, abs(ai)))
            (ti, ti)
        end,
        (p, q) -> (min(p[1], q[1]), max(p[2], q[2])),
        abstol, uprev
    )
end

function _fixed_step_linear_reltol(nlcache, integrator, γΔt, ::Type{T}) where {T}
    (; abstol, reltol) = integrator.opts
    uprev = integrator.uprev
    if !(T <: AbstractFloat) || get_nlstep_data(integrator.f) !== nothing ||
            !(reltol isa Real) || !(abstol isa Real || abstol isa AbstractArray) ||
            isempty(uprev)
        return eps(T)
    end
    r = convert(T, abs(reltol))
    (!isfinite(r) || r <= eps(T)) && return eps(T)
    if abstol isa AbstractArray && (uprev isa Number || axes(abstol) != axes(uprev))
        return eps(T)
    end
    tol_min, tol_max = _tol_extrema(r, abstol, uprev)
    f_scale = γΔt === nothing ? zero(T) :
        convert(T, abs(γΔt)) * convert(T, maxabs(get_fu(nlcache)))
    denom = max(tol_max, f_scale)
    (!isfinite(tol_min) || !isfinite(denom) || iszero(denom)) && return eps(T)
    raw = tol_min / denom
    return isfinite(raw) ? clamp(raw, eps(T), r) : eps(T)
end

function set_inner_linear_reltol!(nlcache, integrator, γΔt = nothing)
    lincache = get_linear_cache(nlcache)
    lincache === nothing && return nothing
    NonlinearSolveBase.needs_concrete_A(lincache.alg) && return nothing
    (; adaptive, reltol) = integrator.opts
    if adaptive && reltol isa Number
        iszero(lincache.abstol) && lincache.reltol == reltol && return nothing
        set_linear_reltol!(lincache, reltol)
    else
        T = real(eltype(get_u(nlcache)))
        tol = if !(T <: AbstractFloat)
            eps(real(one(eltype(get_u(nlcache)))))
        elseif adaptive
            eps(T)
        else
            _fixed_step_linear_reltol(nlcache, integrator, γΔt, T)
        end
        if !iszero(lincache.abstol) || lincache.reltol != tol
            LinearSolve.update_tolerances!(
                lincache; abstol = zero(lincache.abstol), reltol = tol
            )
        end
    end
    return nothing
end

function reuse_jac_kwargs(W, assemble)
    assemble || return (; jac_prototype = W)
    return (; jac = WReuseJac(Ref(W)), jac_prototype = zero_stored!(similar(concretize(W))))
end

# cuSPARSE matrices have no `fill!`, so a sparse matrix is zeroed through its stored values
zero_stored!(A) = fill!(A, false)
zero_stored!(A::AbstractSparseMatrix) = (nonzeros(A) .= false; A)

"""
    is_split_W(W) -> Bool

Whether `W` is kept split as a concrete Jacobian `J` and a scalar shift `gamma` — a
`WOperator` over a plain matrix, which `build_J_W` only produces for a linear solver that
consumes the split form (`LHLFactorization`). Such a `W` is reused as the operator itself:
the linear solver reduces `J` once and reads each new `gamma` off the operator, and both
are lost the moment `W` is assembled.
"""
is_split_W(W) = W isa WOperator && W.J isa AbstractMatrix

"""
    build_nlsolver(alg, [nlalg,] u, uprev, p, t, dt, f, rate_prototype,
                   uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits, γ, c, [α,]
                   iip, verbose) -> AbstractNLSolver

Construct the nonlinear solver used by an implicit integrator algorithm.

# Arguments

  - `alg`: the implicit ODE, DAE, or stochastic integrator algorithm that owns
    the stage equation and differentiation configuration.
  - `nlalg`: optional nonlinear-solver algorithm. When omitted, `alg.nlsolve` is
    used.
  - `u`, `uprev`: current- and previous-state prototypes used to size solver
    workspaces.
  - `p`, `t`, `dt`: problem parameters, initial time, and initial step size.
  - `f`: the ODE or DAE function used by the implicit stage equation.
  - `rate_prototype`: derivative prototype used to size rate workspaces.
  - `uEltypeNoUnits`, `uBottomEltypeNoUnits`, `tTypeNoUnits`: unitless scalar
    types chosen by the integrator cache constructor.
  - `γ`, `c`: diagonal stage coefficient and stage abscissa.
  - `α`: optional stage scaling; defaults to `1`.
  - `iip`: `Val(true)` for an in-place problem and `Val(false)` for an
    out-of-place problem.
  - `verbose`: the integrator's differential-equation verbosity configuration.

# Returns

An [`OrdinaryDiffEqCore.AbstractNLSolver`](@ref). Its concrete type and cache are
implementation details; solver packages should retain the returned object and
operate on it through the documented nonlinear-solver interfaces. The factory
may retain aliases to the supplied prototypes as solver-owned workspace.

# Failure behavior

Unsupported nonlinear-solver algorithms fail by dispatch. A homotopy nonlinear
solver requested for a DAE throws `ArgumentError`; failures from Jacobian,
linear-solver, or inner nonlinear-solver initialization propagate to the caller.

# Solver-author usage

Implicit algorithm cache constructors call this factory once with their real
algorithm and problem prototypes, then pass the returned object to
[`nlsolve!`](@ref) for each stage. For example, a DIRK cache constructor uses the
form

```julia
nlsolver = build_nlsolver(
    alg, u, uprev, p, t, dt, f, rate_prototype,
    uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits,
    gamma, stage_abscissa, iip, verbose
)
```
"""
function build_nlsolver(
        alg, u, uprev, p, t, dt, f::F, rate_prototype,
        ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits},
        ::Type{tTypeNoUnits}, γ, c,
        iip, verbose
    ) where {F, uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    return build_nlsolver(
        alg, u, uprev, p, t, dt, f, rate_prototype, uEltypeNoUnits,
        uBottomEltypeNoUnits,
        tTypeNoUnits, γ, c, 1, iip, verbose
    )
end

function build_nlsolver(
        alg, u, uprev, p, t, dt, f::F, rate_prototype,
        ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits},
        ::Type{tTypeNoUnits}, γ, c, α,
        iip, verbose
    ) where {F, uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    return build_nlsolver(
        alg, alg.nlsolve, u, uprev, p, t, dt, f, rate_prototype, uEltypeNoUnits,
        uBottomEltypeNoUnits, tTypeNoUnits, γ, c, α, iip, verbose
    )
end

# A DAE stage never reuses `W`, so the inner solver differentiates this residual itself and a
# dual-number backend calls it with a dual `z`; the cache's stage buffers hold the problem's
# own element type and cannot take the duals.
@inline function dae_stage_buffers(
        ustep::AbstractArray{T}, dustep::AbstractArray{T}, ::AbstractArray{T}
    ) where {T}
    return ustep, dustep
end
@inline function dae_stage_buffers(ustep, dustep, resid)
    R = eltype(resid)
    return similar(ustep, R), similar(dustep, R)
end

# The DAE kernel writes `du` at the stage into its second argument and the residual into its
# sixth, the reverse of the ODE kernel's single output: `dustep` is scratch, and the residual
# goes to the buffer the inner solver owns.
function daenlf(resid, z, p)
    tmp, ustep, α, tstep, dustep, invγdt, _p, uprev, f = p
    us, dus = dae_stage_buffers(ustep, dustep, resid)
    return _compute_rhs!(tmp, dus, us, α, tstep, resid, invγdt, _p, uprev, f, z)[1]
end

function odenlf(ztmp, z, p)
    tmp, ustep, γ, α, tstep, k, invγdt, method, _p, dt, f = p
    return _compute_rhs!(
        tmp, ztmp, ustep, γ, α, tstep, k, invγdt, method, _p, dt, f, z
    )[1]
end

# ---------------------------------------------------------------------------------------
# Stage-coordinate adapters for the `precondition`/`postcondition` solver options
#
# The unknown of the stage `NonlinearProblem` is the increment `z`, not the ODE state: the
# state at the stage is `ustep = tmp + γ⋅z` (`DIRK`) or `ustep = z`
# (`COEFFICIENT_MULTISTEP`), and the problem's parameter object is the internal tuple
# assembled by `build_nlsolver`/`initialize!` rather than the ODE's `p`. A user's corrector
# is written against the state and the ODE parameters, so it is conjugated with that affine
# map instead of being forwarded verbatim — `H` acting on `z` would clip an increment as
# though it were a concentration.

"""
    StageConditioner{iip, kind}(h, ubuf, uprevbuf, tmp, γ, method, p, pred)

Adapter presenting the stage state `ustep` and the ODE parameters to a `precondition`
(`kind === :pre`) or `postcondition` (`kind === :post`) supplied to
[`NonlinearSolveAlg`](@ref), and mapping a corrected state back to the stage increment.

The stage data defining that map is held here and refreshed by
[`refresh_stage_conditioners!`](@ref) rather than read from the parameter object the
corrector is handed: `reinit!` updates the inner cache's `p` but not its `prob`, and it is
`prob.p` that reaches a corrector, so those parameters are the ones the cache was *built*
with — a `tmp` and a `method` from before the first step.
"""
mutable struct StageConditioner{iip, kind, H, B, uType, γType, pType}
    const h::H
    const ubuf::B
    const uprevbuf::B
    tmp::uType
    γ::γType
    method::MethodType
    p::pType
    # The corrected stage predictor, and whether the next in-loop call is the first of this
    # stage. `reinit!` refreshes the inner cache's iterate but not the previous-iterate
    # buffer it hands a corrector, so on the first commit after a `reinit!` that buffer
    # still holds the *previous* stage's last `z` — read through the current stage's `tmp`
    # it is not a state at all. The predictor is what "the previous iterate" means there.
    pred::uType
    at_predictor::Bool
    # `init` evaluates the residual and corrects the initial guess as soon as the cache is
    # built, which for the stage problem happens before any stage exists: `tmp` is still a
    # zero buffer and the iterate is a placeholder. Staying inert until the first
    # `initialize!` keeps a user's `G`/`H` from being called on that placeholder state.
    active::Bool
end

function StageConditioner{iip, kind}(
        h::H, ubuf::B, uprevbuf::B, tmp::uType, γ::γType, method, p::pType, pred::uType
    ) where {iip, kind, H, B, uType, γType, pType}
    return StageConditioner{iip, kind, H, B, uType, γType, pType}(
        h, ubuf, uprevbuf, tmp, γ, method, p, pred, false, false
    )
end

# `precondition`: only the iterate and the parameters are remapped. The residual stays the
# stage residual — it is what the solver actually has, and it has no reading as a state.
function (c::StageConditioner{false, :pre})(fu, z, _)
    c.active || return fu
    return c.h(fu, compute_ustep(c.tmp, c.γ, z, c.method), c.p)
end

function (c::StageConditioner{true, :pre})(fu, z, _)
    c.active || return nothing
    c.h(fu, compute_ustep!(c.ubuf, c.tmp, c.γ, z, c.method), c.p)
    return nothing
end

# The inverse map is applied to the *change* the corrector made, `z + (H(ustep) - ustep)/γ`,
# rather than by recomputing `(H(ustep) - tmp)/γ`. The two agree in exact arithmetic, but
# only the first returns `z` bit-for-bit when the corrector leaves the state alone — and a
# limiter is inactive exactly when the iteration is converging, where a one-ulp perturbation
# of `z` is not harmless: it is enough to stop the stage residual from being exactly zero,
# which in turn stops the inner cache (deliberately given zero tolerances) from ever
# terminating, and `nlsolve!` reads a zero displacement from a non-terminated cache as a
# rejected trial step rather than as convergence.
function (c::StageConditioner{false, :post})(z, zprev, _, cache)
    c.active || return z
    zprev = take_previous_iterate!(c, zprev)
    c.method === COEFFICIENT_MULTISTEP && return c.h(z, zprev, c.p, cache)
    tmp, γ = c.tmp, c.γ
    ustep = compute_ustep(tmp, γ, z, c.method)
    uprevstep = compute_ustep(tmp, γ, zprev, c.method)
    return z + (c.h(ustep, uprevstep, c.p, cache) - ustep) / γ
end

function (c::StageConditioner{true, :post})(z, zprev, _, cache)
    c.active || return z
    zprev = take_previous_iterate!(c, zprev)
    if c.method === COEFFICIENT_MULTISTEP
        c.h(z, zprev, c.p, cache)
        return z
    end
    ustep, uprevstep, tmp, γ = c.ubuf, c.uprevbuf, c.tmp, c.γ
    @.. ustep = tmp + γ * z
    @.. uprevstep = tmp + γ * zprev
    c.h(ustep, uprevstep, c.p, cache)
    # `tmp + γ * z` is recomputed rather than kept in a third buffer: it is the same
    # deterministic expression as above, so an untouched `ustep` cancels exactly.
    @.. z = z + (ustep - (tmp + γ * z)) / γ
    return z
end

# The first in-loop commit of a stage follows the predictor, not the previous stage's last
# iterate (see the `pred` field).
function take_previous_iterate!(c::StageConditioner, zprev)
    c.at_predictor || return zprev
    c.at_predictor = false
    return c.pred
end

set_stage_predictor!(::Any, z) = nothing
function set_stage_predictor!(c::StageConditioner{true, :post}, z)
    copyto!(c.pred, z)
    c.at_predictor = true
    return nothing
end
function set_stage_predictor!(c::StageConditioner{false, :post}, z)
    c.pred = z
    c.at_predictor = true
    return nothing
end

# `nothing` stays `nothing` so that `init` never sees an inert conditioning keyword.
build_stage_conditioner(::Val, ::Val, ::Nothing, u, tmp, γ, p) = nothing

function build_stage_conditioner(::Val{iip}, ::Val{kind}, h, u, tmp, γ, p) where {iip, kind}
    ubuf, uprevbuf = iip ? (zero(u), zero(u)) : (nothing, nothing)
    pred = iip ? zero(u) : u
    return StageConditioner{iip, kind}(h, ubuf, uprevbuf, tmp, γ, DIRK, p, pred)
end

resize_conditioner!(::Any, ::Int) = nothing
function resize_conditioner!(c::StageConditioner{true}, i::Int)
    resize!(c.ubuf, i)
    resize!(c.uprevbuf, i)
    resize!(c.pred, i)
    return nothing
end

refresh_stage_conditioner!(::Any, tmp, γ, method, p) = nothing
function refresh_stage_conditioner!(c::StageConditioner, tmp, γ, method, p)
    c.tmp = tmp
    c.γ = γ
    c.method = method
    c.p = p
    c.at_predictor = false
    c.active = true
    return nothing
end

"""
    refresh_stage_conditioners!(nlcache, tmp, γ, method, p)

Point the stage conditioners at the data of the stage about to be solved. Called from
`initialize!`, which is the one place that knows all four: `method` in particular flips
between `DIRK` and `COEFFICIENT_MULTISTEP` within a single BDF solve.
"""
function refresh_stage_conditioners!(nlcache::NonlinearSolveCache, tmp, γ, method, p)
    refresh_stage_conditioner!(nlcache.precondition, tmp, γ, method, p)
    refresh_stage_conditioner!(nlcache.postcondition, tmp, γ, method, p)
    return nothing
end

"""
    apply_stage_predictor!!(nlsolver) -> z

Apply the `postcondition` corrector once to the stage predictor, the stage analogue of the
`H(u0, u0, p)` correction NonlinearSolve applies to an initial guess when a cache is built.
`reinit!` does not redo that correction, so without this the first residual of every stage
would be evaluated at an uncorrected iterate. The corrected predictor is also what the
stage's first in-loop correction sees as its previous iterate.
"""
function apply_stage_predictor!!(nlsolver)
    post = nlsolver.cache.postcondition
    post === nothing && return nlsolver.z
    z = nlsolver.z = post(nlsolver.z, nlsolver.z, nothing, nothing)
    set_stage_predictor!(post, z)
    return z
end

# Keywords for the stage `init`. Splatting an empty NamedTuple when neither option is in
# use keeps the untouched path byte-identical to before.
function conditioning_kwargs(nlcache::NonlinearSolveCache)
    return conditioning_kwargs(nlcache.precondition, nlcache.postcondition)
end
conditioning_kwargs(::Nothing, ::Nothing) = (;)
conditioning_kwargs(pre, ::Nothing) = (; precondition = pre)
conditioning_kwargs(::Nothing, post) = (; postcondition = post)
conditioning_kwargs(pre, post) = (; precondition = pre, postcondition = post)

# `odenlf`/`daenlf` write the stage state and `f`'s output through the preallocated
# `Float64` buffers carried in the problem's parameter tuple, and an `AutoSpecialize` `f` is
# a `FunctionWrapper` accepting only `Float64` and OrdinaryDiffEq's own one-chunk duals, so
# the in-place stage residual cannot be evaluated at `ForwardDiff.Dual`. Normally nothing
# tries: the reused `W` is handed to the inner solver as its Jacobian. A `precondition`
# removes that reuse — `W` is the Jacobian of the raw residual, not of the composed one — so
# the inner solver differentiates the residual itself, and a dual-based AD backend fails deep
# inside ForwardDiff. Refuse up front instead.
function check_precondition_differentiable(nlalg::NonlinearSolveAlg, iip::Bool)
    (iip && nlalg.precondition !== nothing) || return nothing
    autodiff = hasproperty(nlalg.alg, :autodiff) ? nlalg.alg.autodiff : nothing
    # `nothing` is "let NonlinearSolve pick", and it picks ForwardDiff for these problems.
    isduals = autodiff === nothing || autodiff isa AutoForwardDiff ||
        autodiff isa ADTypes.AutoPolyesterForwardDiff
    isduals || return nothing
    throw(
        ArgumentError(
            "`precondition` on an in-place problem needs an inner algorithm that does not \
            build its Jacobian with ForwardDiff: it disables reuse of the integrator's `W` \
            (which is the Jacobian of the raw stage residual, not of the preconditioned \
            one), and the in-place stage residual writes through preallocated `Float64` \
            buffers that dual numbers cannot be stored in. Pass an explicit non-dual \
            backend, e.g. `NonlinearSolveAlg(NewtonRaphson(autodiff = AutoFiniteDiff()); \
            precondition = ...)`, or state the problem out-of-place, where the residual \
            allocates and every backend works."
        )
    )
end

check_precondition_differentiable(nlalg, iip::Bool) = nothing

# The stage system's relation to the ODE state is only known for the residuals built here.
function check_conditioning_supported(nlalg::NonlinearSolveAlg, f, isdae::Bool)
    (nlalg.precondition === nothing && nlalg.postcondition === nothing) && return nothing
    opt = nlalg.precondition !== nothing ? "precondition" : "postcondition"
    isdae && throw(
        ArgumentError(
            "`$(opt)` is not supported for `DAEProblem`s: the stage residual is the \
            implicit DAE residual and its unknown is the state increment, so the option's \
            state-space contract does not apply."
        )
    )
    (hasproperty(f, :nlstep_data) && f.nlstep_data !== nothing) && throw(
        ArgumentError(
            "`$(opt)` is not supported when the ODE function carries `nlstep_data`: the \
            stage system is generated by ModelingToolkit and OrdinaryDiffEq has no map \
            from its unknowns back to the ODE state to state the option in."
        )
    )
    return nothing
end

check_conditioning_supported(nlalg, f, isdae::Bool) = nothing

# `dF/du` and `dF/d(du)` storage with the wrappers that differentiate them, which are `nothing`
# when the user supplies the Jacobian(s).
@inline function OrdinaryDiffEqDifferentiation.dae_jac_at_z(
        nlsolver::NLSolver{<:NonlinearSolveAlg}, next_step::Bool
    )
    return next_step || stage_predictor(nlsolver.alg) !== nothing
end

function OrdinaryDiffEqDifferentiation.dae_jac_du_eval(
        nlsolver::NLSolver{<:NonlinearSolveAlg}, integrator, next_step::Bool
    )
    invγdt = _cj_for_state(dae_invγdt(nlsolver, integrator), nlsolver.tmp)
    use_z = OrdinaryDiffEqDifferentiation.dae_jac_at_z(nlsolver, next_step)
    return use_z ?
        @.((nlsolver.tmp + nlsolver.α * nlsolver.z) * invγdt) :
        @.(nlsolver.tmp * invγdt)
end

function OrdinaryDiffEqDifferentiation.resize_dae_u_wrapper!(
        uf_u::DAEJacobianCombinedWrapper, u, i::Int
    )
    resize!(uf_u.tmp, i)
    resize!(uf_u.uprev, i)
    return uf_u
end

function build_dae_jacobians(alg, nlalg, nf, f, p, t, J, du1, u, uprev, ztmp, dz, α, invγdt, tmp)
    J_du = zero_stored!(similar(J))
    if islinear(f) || SciMLBase.has_jac(f) ||
            (SciMLBase.has_jac_u(f) && SciMLBase.has_jac_du(f))
        return DAEJacobiansCache(J_du, nothing, nothing, nothing, nothing, nothing, zero(one(inv(oneunit(t)))))
    end
    jac_alg = with_inner_autodiff(alg, nlalg)
    ad = alg_autodiff(jac_alg)
    if eltype(uprev) <: Complex &&
            ADTypes.dense_ad(ad) isa Union{AutoForwardDiff, ADTypes.AutoPolyesterForwardDiff}
        autodiff = ad isa ADTypes.AutoSparse ?
            ConstructionBase.setproperties(ad, (; dense_ad = AutoFiniteDiff())) :
            AutoFiniteDiff()
        jac_alg = remake(jac_alg; autodiff)
    end
    uf_u = DAEJacobianCombinedWrapper(f, p, α, invγdt, copy(tmp), copy(uprev), t)
    uf_du = DAEJacobianDuWrapper(f, p, copy(uprev), t)
    dae_jac_alg = with_jac_sparsity(jac_alg, J, uf_u, uf_du, du1, u)
    jac_config_u = build_jac_config(dae_jac_alg, nf, uf_u, du1, uprev, u, ztmp, dz)
    jac_config_du = build_jac_config(dae_jac_alg, nf, uf_du, du1, uprev, u, ztmp, dz)
    return DAEJacobiansCache(
        J_du, uf_u, uf_du, jac_config_u, jac_config_du, jac_alg, zero(one(inv(oneunit(t))))
    )
end

function build_dae_jacobians(f, p, t, J, uprev, α, invγdt, tmp)
    if SciMLBase.has_jac(f) || (SciMLBase.has_jac_u(f) && SciMLBase.has_jac_du(f))
        return DAEJacobiansConstantCache(copy(J), nothing, nothing, zero(one(inv(oneunit(t)))))
    end
    uf_u = DAEResidualDerivativeWrapper(f, p, α, invγdt, copy(tmp), copy(uprev), t)
    uf_du = DAEJacobianDuDerivativeWrapper(f, p, copy(uprev), t)
    return DAEJacobiansConstantCache(copy(J), uf_u, uf_du, zero(one(inv(oneunit(t)))))
end

function build_nlsolver(
        alg,
        nlalg::Union{
            NLFunctional, NLAnderson, NLNewton, NonlinearSolveAlg,
            HomotopyNonlinearSolveAlg,
        },
        u, uprev, p, t, dt,
        f::F, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits},
        γ, c, α,
        ::Val{true}, verbose
    ) where {
        F, uEltypeNoUnits, uBottomEltypeNoUnits,
        tTypeNoUnits,
    }
    #TODO
    #nlalg = SciMLBase.handle_defaults(alg, nlalg)
    # define unitless type
    uTolType = real(uBottomEltypeNoUnits)
    isdae = alg isa DAEAlgorithm

    # define fields of non-linear solver
    z = zero(u)
    tmp = zero(u)
    ztmp = zero(u)

    # build cache of non-linear solver
    ustep = zero(u)
    tstep = zero(t)
    k = zero(rate_prototype)
    atmp = similar(u, uEltypeNoUnits)
    atmp .= false
    dz = zero(u)

    if nlalg isa HomotopyNonlinearSolveAlg
        isdae && throw(
            ArgumentError(
                "HomotopyNonlinearSolveAlg does not support DAE problems: the step-size " *
                    "embedding degenerates the algebraic equations at λ = 0."
            )
        )
        γ = tTypeNoUnits(γ)
        α = tTypeNoUnits(α)
        invγdt = inv(oneunit(t) * one(uTolType))
        nlfunc = NonlinearFunction{true, SciMLBase.FullSpecialize}(homotopy_odenlf)
        nf = Ref(0)
        nlp_params = (tmp, ustep, γ, α, tstep, k, invγdt, DIRK, p, dt, f, nf)
        prob = SciMLBase.HomotopyProblem{true}(
            nlfunc, ztmp, nlp_params; λspan = (zero(γ), one(γ))
        )
        cache_abstol = nlalg.abstol === nothing ? zero(nlalg.κ * one(uTolType)) :
            nlalg.abstol
        cache = _init_homotopy_nonlinear_cache(
            prob, nlalg, cache_abstol, verbose.nonlinear_verbosity
        )
        nlcache = HomotopyNonlinearSolveCache(
            ustep, tstep, k, invγdt, nlfunc, nf, verbose.nonlinear_verbosity, cache, false
        )
    elseif nlalg isa Union{NLNewton, NonlinearSolveAlg}
        nf = nlsolve_f(f, alg)

        # TODO: check if the solver is iterative
        weight = zero(u)

        if islinear(f) || SciMLBase.has_jac(f) ||
                (SciMLBase.has_jac_u(f) && SciMLBase.has_jac_du(f))
            du1 = rate_prototype
            uf = nothing
            jac_config = nothing
        else
            du1 = zero(rate_prototype)
            if isdae
                uf = DAEResidualJacobianWrapper(alg, f, p, α, inv(γ * dt), tmp, uprev, t)
            else
                uf = build_uf(alg, nf, t, p, Val(true))
            end
            jac_config = build_jac_config(alg, nf, uf, du1, uprev, u, ztmp, dz)
        end
        J, W = build_J_W(alg, u, uprev, p, t, dt, f, jac_config, uEltypeNoUnits, Val(true))

        tType = typeof(t)
        invγdt = inv(oneunit(t) * one(uTolType))

        if nlalg isa NonlinearSolveAlg
            check_conditioning_supported(nlalg, f, isdae)
            check_precondition_differentiable(nlalg, true)
            γ = tTypeNoUnits(γ)
            α = tTypeNoUnits(α)
            dt = tTypeNoUnits(dt)
            precondition = build_stage_conditioner(
                Val(true), Val(:pre), nlalg.precondition, u, tmp, float(γ), p
            )
            postcondition = build_stage_conditioner(
                Val(true), Val(:post), nlalg.postcondition, u, tmp, float(γ), p
            )
            # A matrix-free W (a `WOperator` wrapping a `JVPCache`, built for a Krylov
            # linear solver) is reused as an operator: NonlinearSolve applies it via
            # `mul!` rather than rebuilding a residual-derived AD JVP.
            matrixfree_W = W isa WOperator && W.J isa AbstractSciMLOperator
            inner_alg = _nlalg_with_linsolve(
                nlalg.alg,
                wrapprecs(default_krylov_warm_start(alg.linsolve), W, weight)
            )
            # A linear operator `f` keeps an operator `W` whatever the linear solver is, so a
            # factorization needs the matrix assembled. Only LHL takes a matrix and its shift.
            inner_linsolve = descent_linsolve(inner_alg)
            assemble_W = !(W isa AbstractSciMLOperator) || (
                isconvertible(W) && !(W isa WOperator && W.J isa ScalarOperator) &&
                    NonlinearSolveBase.needs_concrete_A(inner_linsolve) &&
                    !(
                    inner_linsolve isa LinearSolve.LHLFactorization &&
                        (!matrixfree_W || W.J isa MatrixOperator)
                )
            )
            # `W` is the Jacobian of the *raw* stage residual, so handing it to the inner
            # solver as the Jacobian of a preconditioned one would be a lie; let the inner
            # solver differentiate the composition it actually solves.
            nlstep_data = get_nlstep_data(f)
            use_w_reuse = nlstep_data === nothing &&
                precondition === nothing &&
                (!isdae || (takes_stale_jacobian(nlalg.alg) && (inner_linsolve === nothing || NonlinearSolveBase.needs_concrete_A(inner_linsolve)))) &&
                (
                (W isa AbstractMatrix && !(W isa AbstractSciMLOperator)) ||
                    (matrixfree_W && !isdae) || is_split_W(W)
            )
            # Built before any linear solver takes a `J` that cannot hold the pattern.
            dae_jacobians = isdae && use_w_reuse ?
                build_dae_jacobians(alg, nlalg, nf, f, p, t, J, du1, u, uprev, ztmp, dz, α, invγdt, tmp) :
                nothing
            prob = if nlstep_data !== nothing
                nlstep_data.nlprob
            else
                nlf = isdae ? daenlf : odenlf
                nlp_params = if isdae
                    (tmp, ustep, α, tstep, k, invγdt, p, uprev, f)
                else
                    (tmp, ustep, γ, α, tstep, k, invγdt, DIRK, p, dt, f)
                end
                if use_w_reuse
                    NonlinearProblem(
                        NonlinearFunction{true, SciMLBase.FullSpecialize}(
                            nlf; reuse_jac_kwargs(W, assemble_W)...
                        ),
                        ztmp, nlp_params
                    )
                else
                    NonlinearProblem(
                        NonlinearFunction{true, SciMLBase.FullSpecialize}(nlf),
                        ztmp, nlp_params
                    )
                end
            end
            # The integrator owns the convergence decision, exactly as it does for `NLNewton`:
            # `nlsolve!` drives this cache one `step!` at a time and stops on its own weighted
            # `κ`/`η` test. Zero tolerances keep the inner solver's own criterion from ever
            # firing first — otherwise it terminates on an absolute residual bound unrelated to
            # the integrator's tolerances (and scaled by `1/(γ·dt)`, so it is trivially met once
            # `dt` grows), after which `step!` becomes a no-op, every later outer iteration sees
            # `ndz == 0`, and the outer test reads that as perfect convergence and accepts the
            # step with an unconverged stage.
            cache = init(
                prob, inner_alg; verbose = verbose.nonlinear_verbosity,
                abstol = zero(uTolType), reltol = zero(uTolType),
                termination_condition = _inner_termination(),
                linsolve_kwargs = (; reltol = _inner_lintol(uTolType)),
                conditioning_kwargs(precondition, postcondition)...
            )
            if cache isa NonlinearSolveNoInitCache
                # An inner algorithm with no `__init` (every SimpleNonlinearSolve algorithm)
                # lands in this fallback cache, which only records the kwargs and splats them
                # into a complete `solve` per outer iteration — it cannot be driven one
                # `step!` at a time, so the integrator cannot own its convergence. The zeroed
                # tolerances above would then make every inner solve run to `MaxIters`
                # (except when the residual lands on exactly 0.0), so rebuild without them:
                # the inner solver terminates on its own default (nonzero) tolerances.
                cache = init(
                    prob, inner_alg; verbose = verbose.nonlinear_verbosity,
                    conditioning_kwargs(precondition, postcondition)...
                )
            end
            # Smoothed estimate `W \ tmp` reuses the inner solver's own W factorization (see
            # NonlinearSolveCache); `nothing` when it exposes none (native scalar/StaticArray
            # solve) falls back to the raw estimate.
            est_linsolve = use_w_reuse ? get_linear_cache(cache) : nothing
            nlcache = NonlinearSolveCache(
                ustep, tstep, k, atmp, invγdt, prob, cache,
                use_w_reuse ? J : nothing,
                use_w_reuse ? W : nothing,
                use_w_reuse ? uf : nothing,
                use_w_reuse ? jac_config : nothing,
                (use_w_reuse && uf !== nothing) ? du1 : nothing,
                weight,
                dz,
                est_linsolve,
                true, true, true, zero(tstep),
                # a split `W` absorbs a new `γΔt` in O(n²), so it takes every one
                is_split_W(W) ? zero(tType) : tType(nlalg.new_W_dt_cutoff), t,
                dae_jacobians, false, real(zero(eltype(u))) * invγdt, precondition, postcondition,
                false, nothing
            )
        else
            dae_jacobians = isdae ?
                build_dae_jacobians(alg, nlalg, nf, f, p, t, J, du1, u, uprev, ztmp, dz, α, invγdt, tmp) :
                nothing
            du = isdae ? k : nothing # k will be overwritten at solve time, but has the right type.
            linprob = LinearProblem(W, _vec(k), (du, u, p, t); u0 = _vec(dz))
            linsolver = _newton_lhl(default_krylov_warm_start(alg.linsolve))
            precs = if isnothing(linsolver)
                Pl = LinearSolve.InvPreconditioner(_WeightPreconditioner(_vec(weight)))
                Pr = _WeightPreconditioner(_vec(weight))
                (; Pl, Pr)
            else
                (;)
            end
            linsolve = init(
                linprob, wrapprecs(linsolver, W, weight);
                precs...,
                alias = LinearAliasSpecifier(alias_A = true, alias_b = true),
                assumptions = LinearSolve.OperatorAssumptions(true; nonstructural_zeros = nlalg.nonstructural_zeros),
                verbose = verbose.linear_verbosity
            )

            nlcache = NLNewtonCache(
                ustep, tstep, k, atmp, dz, J, W, true,
                true, true, tType(dt), du1, uf, jac_config,
                linsolve, weight, invγdt, tType(nlalg.new_W_dt_cutoff), t,
                dae_jacobians
            )
        end
    elseif nlalg isa NLFunctional
        nlcache = NLFunctionalCache(ustep, tstep, k, atmp, dz)
    elseif nlalg isa NLAnderson
        max_history = min(nlalg.max_history, nlalg.max_iter, length(z))
        Δz₊s = [zero(z) for i in 1:max_history]
        Q = Matrix{uEltypeNoUnits}(undef, length(z), max_history)
        R = Matrix{uEltypeNoUnits}(undef, max_history, max_history)
        γs = Vector{uEltypeNoUnits}(undef, max_history)

        dzold = zero(z)
        z₊old = zero(z)

        nlcache = NLAndersonCache(
            ustep, tstep, atmp, k, dz, dzold, z₊old, Δz₊s, Q, R, γs,
            0,
            nlalg.aa_start, nlalg.droptol
        )
    end

    # build non-linear solver
    ηold = one(t)

    return NLSolver{true, tTypeNoUnits}(
        z, tmp, ztmp, tTypeNoUnits(γ), c, α, nlalg, nlalg.κ,
        nlalg.fast_convergence_cutoff, ηold, 0, nlalg.max_iter,
        Divergence, nlcache
    )
end

function oopdaenlf(z, p)
    tmp, α, tstep, invγdt, _p, uprev, f = p
    return _compute_rhs(tmp, α, tstep, invγdt, _p, uprev, f, z)[1]
end

function oopodenlf(z, p)
    tmp, γ, α, tstep, invγdt, method, _p, dt, f = p
    return _compute_rhs(tmp, γ, α, tstep, invγdt, method, _p, dt, f, z)[1]
end

# `cache` is not always inferred. Inlined, this would be a slow run-time dispatch on all the fields.
@noinline function oop_stage_cache(
        cache, prob, J, W, uf, linsolve, tstep, t, invγdt, new_W_dt_cutoff,
        dae_jacobians, precondition, postcondition, autodiff
    )
    return NonlinearSolveCache(
        nothing, tstep, nothing, nothing, invγdt, prob, cache, J, W, uf,
        nothing, nothing, nothing, nothing, linsolve,
        true, true, true, zero(tstep), new_W_dt_cutoff, t, dae_jacobians,
        false, real(zero(eltype(prob.u0))) * invγdt, precondition,
        postcondition, false, autodiff
    )
end

function build_nlsolver(
        alg,
        nlalg::Union{
            NLFunctional, NLAnderson, NLNewton, NonlinearSolveAlg,
            HomotopyNonlinearSolveAlg,
        },
        u, uprev, p,
        t, dt,
        f::F, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits},
        γ, c, α,
        ::Val{false}, verbose
    ) where {
        F, uEltypeNoUnits, uBottomEltypeNoUnits,
        tTypeNoUnits,
    }
    #TODO
    #nlalg = SciMLBase.handle_defaults(alg, nlalg)
    # define unitless type
    uTolType = real(uBottomEltypeNoUnits)
    isdae = alg isa DAEAlgorithm

    # define fields of non-linear solver
    z = u
    tmp = u
    ztmp = u

    # build cache of non-linear solver
    tstep = zero(t)

    if nlalg isa HomotopyNonlinearSolveAlg
        isdae && throw(
            ArgumentError(
                "HomotopyNonlinearSolveAlg does not support DAE problems: the step-size " *
                    "embedding degenerates the algebraic equations at λ = 0."
            )
        )
        γ = tTypeNoUnits(γ)
        α = tTypeNoUnits(α)
        invγdt = inv(oneunit(t) * one(uTolType))
        nlfunc = NonlinearFunction{false, SciMLBase.FullSpecialize}(homotopy_oopodenlf)
        nf = Ref(0)
        nlp_params = (tmp, γ, α, tstep, invγdt, DIRK, p, dt, f, nf)
        prob = SciMLBase.HomotopyProblem{false}(
            nlfunc, zero(z), nlp_params; λspan = (zero(γ), one(γ))
        )
        cache_abstol = nlalg.abstol === nothing ? zero(nlalg.κ * one(uTolType)) :
            nlalg.abstol
        cache = _init_homotopy_nonlinear_cache(
            prob, nlalg, cache_abstol, verbose.nonlinear_verbosity
        )
        nlcache = HomotopyNonlinearSolveCache(
            nothing, tstep, nothing, invγdt, nlfunc, nf,
            verbose.nonlinear_verbosity, cache, false
        )
    elseif nlalg isa Union{NLNewton, NonlinearSolveAlg}
        nf = nlsolve_f(f, alg)
        if isdae
            uf = DAEResidualDerivativeWrapper(f, p, α, inv(γ * dt), tmp, uprev, t)
        else
            uf = build_uf(alg, nf, t, p, Val(false))
        end

        tType = typeof(t)
        invγdt = inv(oneunit(t) * one(uTolType))

        J, W = build_J_W(alg, u, uprev, p, t, dt, f, nothing, uEltypeNoUnits, Val(false))
        if nlalg isa NonlinearSolveAlg
            check_conditioning_supported(nlalg, f, isdae)
            γ = tTypeNoUnits(γ)
            α = tTypeNoUnits(α)
            dt = tTypeNoUnits(dt)
            if isdae && (SciMLBase.has_jac(f) || (SciMLBase.has_jac_u(f) && SciMLBase.has_jac_du(f))) &&
                    f.jac_prototype === nothing && ArrayInterface.isstructured(J)
                J = collect(J)
            end
            dae_jacobians = isdae ?
                build_dae_jacobians(f, p, t, J, uprev, α, invγdt, tmp) : nothing
            precondition = build_stage_conditioner(
                Val(false), Val(:pre), nlalg.precondition, u, tmp, float(γ), p
            )
            postcondition = build_stage_conditioner(
                Val(false), Val(:post), nlalg.postcondition, u, tmp, float(γ), p
            )
            # A `StaticWOperator`, or the factorization of an assembled matrix, is the `W` of a
            # concrete `J`. The inner solver factorizes it itself, so it takes the matrix.
            can_reuse_w = get_nlstep_data(f) === nothing &&
                precondition === nothing && nlalg.predictor === nothing &&
                !(J isa AbstractSciMLOperator) &&
                (isdae || !(f.mass_matrix isa AbstractSciMLOperator)) &&
                (!(W isa AbstractSciMLOperator) || W isa StaticWOperator)
            # An iterative linear solver takes products with the current Jacobian instead of `W`,
            # so there is nothing to share.
            base_inner_alg = _nlalg_with_linsolve(nlalg.alg, alg.linsolve)
            inner_linsolve = descent_linsolve(base_inner_alg)
            use_w_reuse = can_reuse_w && takes_stale_jacobian(nlalg.alg) && (
                inner_linsolve === nothing || NonlinearSolveBase.needs_concrete_A(inner_linsolve)
            )
            nlf = isdae ? oopdaenlf : oopodenlf
            nlp_params = if isdae
                (tmp, α, tstep, invγdt, p, uprev, f)
            else
                (tmp, γ, α, tstep, invγdt, DIRK, p, dt, f)
            end
            W_prototype = if use_w_reuse
                W_mat = if isdae
                    dae_jacobian2W(J, dae_jacobians.J_du, oneunit(inv(t)))
                else
                    J - f.mass_matrix * inv(oneunit(_dtgamma_prototype(t, dt, uEltypeNoUnits)))
                end
                if (SciMLBase.has_jac(f) || (isdae && SciMLBase.has_jac_u(f) && SciMLBase.has_jac_du(f))) &&
                        f.jac_prototype === nothing && ArrayInterface.isstructured(W_mat)
                    W_mat = collect(W_mat)
                end
                one_u = one(uEltypeNoUnits)
                if typeof(one(eltype(W_mat)) * one_u) !== typeof(one(eltype(W_mat)))
                    W_mat = W_mat * one_u
                end
                W isa StaticWOperator && W_mat isa StaticArray &&
                    (inner_linsolve === nothing || inner_linsolve isa typeof(\)) ?
                    StaticWOperator(W_mat, false) : W_mat
            else
                nothing
            end
            W_ref = use_w_reuse ? Ref(W_prototype) : nothing
            prob = oop_stage_problem(nlf, copy(ztmp), nlp_params, W_ref)
            # `StaticWOperator` is an immutable operator holding a static LU, so NonlinearSolve
            # bypasses `similar(jac_prototype)` (`MMatrix`) and solves directly with `\`.
            static_W = use_w_reuse && W_prototype isa StaticWOperator
            inner_alg = alg.linsolve === nothing && static_W ?
                _nlalg_with_linsolve(nlalg.alg, (\)) : base_inner_alg
            # Zero tolerances: the integrator owns convergence (see the in-place branch above).
            cache = init(
                prob, inner_alg; verbose = verbose.nonlinear_verbosity,
                abstol = zero(uTolType), reltol = zero(uTolType),
                termination_condition = _inner_termination(),
                linsolve_kwargs = (; reltol = _inner_lintol(uTolType)),
                conditioning_kwargs(precondition, postcondition)...
            )
            if cache isa NonlinearSolveNoInitCache
                # `solve!`-driven fallback cache: it must keep terminating on its own
                # default (nonzero) tolerances (see the in-place branch above).
                # It has no `descent` to ask, and works from an old static `W` if it
                # differentiates at all.
                use_w_reuse = can_reuse_w && W isa StaticWOperator &&
                    hasproperty(nlalg.alg, :autodiff)
                W_ref = if !use_w_reuse
                    nothing
                elseif isdae
                    Ref(dae_jacobian2W(J, dae_jacobians.J_du, oneunit(inv(t))))
                else
                    Ref(W.W)
                end
                prob = oop_stage_problem(nlf, copy(ztmp), nlp_params, W_ref)
                cache = init(
                    prob, inner_alg; verbose = verbose.nonlinear_verbosity,
                    conditioning_kwargs(precondition, postcondition)...
                )
            end
            est_linsolve = use_w_reuse ? get_linear_cache(cache) : nothing
            if est_linsolve !== nothing && est_linsolve.A isa AbstractSciMLOperator
                # An iterative inner solver has no factorization to share.
                est_linsolve = nothing
            end
            # NonlinearSolve replaces a backend that cannot differentiate this problem.
            autodiff = use_w_reuse ?
                NonlinearSolveBase.select_jacobian_autodiff(prob, nlalg.alg.autodiff) :
                nothing
            nlcache = oop_stage_cache(
                cache, prob, use_w_reuse ? J : nothing, W_ref,
                use_w_reuse ? uf : nothing, est_linsolve, tstep, t, invγdt,
                tType(nlalg.new_W_dt_cutoff), use_w_reuse ? dae_jacobians : nothing,
                precondition, postcondition, autodiff
            )
        else
            dae_jacobians = isdae ?
                build_dae_jacobians(f, p, t, J, uprev, α, invγdt, tmp) : nothing
            nlcache = NLNewtonConstantCache(
                tstep, J, W, true, true, true, tType(dt), uf,
                invγdt, tType(nlalg.new_W_dt_cutoff), t,
                dae_jacobians
            )
        end
    elseif nlalg isa NLFunctional
        nlcache = NLFunctionalConstantCache(tstep)
    elseif nlalg isa NLAnderson
        max_history = min(nlalg.max_history, nlalg.max_iter, length(z))
        Δz₊s = Vector{typeof(z)}(undef, max_history)
        Q = Matrix{uEltypeNoUnits}(undef, length(z), max_history)
        R = Matrix{uEltypeNoUnits}(undef, max_history, max_history)
        γs = Vector{uEltypeNoUnits}(undef, max_history)

        dz = u
        dzold = u
        z₊old = u

        nlcache = NLAndersonConstantCache(
            tstep, dz, dzold, z₊old, Δz₊s, Q, R, γs, 0,
            nlalg.aa_start, nlalg.droptol
        )
    end

    # build non-linear solver
    ηold = one(tTypeNoUnits)
    return NLSolver{false, tTypeNoUnits}(
        z, tmp, ztmp, tTypeNoUnits(γ), c, α, nlalg, nlalg.κ,
        nlalg.fast_convergence_cutoff, ηold, 0, nlalg.max_iter,
        Divergence,
        nlcache
    )
end

## Anderson acceleration

"""
    anderson(z, cache) -> accelerated_z

Return an Anderson-accelerated iterate for the fixed-point iteration `z = g(z)`.

`z` is the current iterate and `cache` is the Anderson workspace initialized by
the calling nonlinear solver. The function updates the workspace's iteration
history but returns the accelerated state rather than mutating `z`. Solver
packages that reuse this helper own the workspace's construction and lifetime;
no concrete Anderson cache type is part of this API.

Linear-algebra failures while updating or solving the history least-squares
system propagate to the caller.
"""
@muladd function anderson(z, cache)
    (; dz, Δz₊s, z₊old, dzold, R, Q, γs, history, droptol) = cache

    # increase size of history
    history += 1

    # remove oldest history if maximum size is exceeded
    max_history = length(Δz₊s)
    if history > max_history
        # circularly shift differences of z₊
        for i in 1:(max_history - 1)
            Δz₊s[i] = Δz₊s[i + 1]
        end

        # delete left-most column of QR decomposition
        qrdelete!(Q, R, max_history)

        # update size of history
        history = max_history
    end

    # update history of differences of z₊
    Δz₊s[history] = @.. broadcast = false z - z₊old

    # replace/add difference of residuals as right-most column to QR decomposition
    qradd!(Q, R, _vec(dz .- dzold), history)

    # update cached values
    cache.dzold = dz
    cache.z₊old = z

    # define current Q and R matrices
    Qcur, Rcur = view(Q, :, 1:history), UpperTriangular(view(R, 1:history, 1:history))

    # check condition (TODO: incremental estimation)
    if droptol !== nothing
        while cond(R) > droptol && history > 1
            qrdelete!(Q, R, history)
            history -= 1
            Qcur,
                Rcur = view(Q, :, 1:history),
                UpperTriangular(view(R, 1:history, 1:history))
        end
    end

    # save updated history
    cache.history = history

    # solve least squares problem
    γscur = view(γs, 1:history)
    ldiv!(Rcur, mul!(γscur, Qcur', _vec(dz)))

    # update next iterate
    for i in 1:history
        z = @.. broadcast = false z - γs[i] * Δz₊s[i]
    end

    z
end

"""
    anderson!(z, cache) -> Nothing

Update the current iterate `z` of the fixed-point iteration `z = g(z)` in place
using Anderson acceleration.

`cache` is the Anderson workspace initialized by the calling nonlinear solver.
Both `z` and the workspace history are mutated. Solver packages that reuse this
helper own the workspace's construction and lifetime; no concrete Anderson cache
type is part of this API. Linear-algebra failures propagate to the caller.
"""
@muladd function anderson!(z, cache)
    (; dz, z₊old, dzold, Δz₊s, γs, R, Q, history, droptol) = cache

    # increase size of history
    history += 1

    # remove oldest history if maximum size is exceeded
    max_history = length(Δz₊s)
    if history > max_history
        # circularly shift differences of z₊
        ptr = Δz₊s[1]
        for i in 1:(max_history - 1)
            Δz₊s[i] = Δz₊s[i + 1]
        end
        Δz₊s[max_history] = ptr

        # delete left-most column of QR decomposition
        qrdelete!(Q, R, max_history)

        # update size of history
        history = max_history
    end

    # update history of differences of z₊
    @.. broadcast = false Δz₊s[history] = z - z₊old

    # replace/add difference of residuals as right-most column to QR decomposition
    @.. broadcast = false dzold = dz - dzold
    qradd!(Q, R, _vec(dzold), history)

    # update cached values
    @.. broadcast = false dzold = dz
    @.. broadcast = false z₊old = z

    # define current Q and R matrices
    Qcur, Rcur = view(Q, :, 1:history), UpperTriangular(view(R, 1:history, 1:history))

    # check condition (TODO: incremental estimation)
    if droptol !== nothing
        while cond(R) > droptol && history > 1
            qrdelete!(Q, R, history)
            history -= 1
            Qcur,
                Rcur = view(Q, :, 1:history),
                UpperTriangular(view(R, 1:history, 1:history))
        end
    end

    # save updated history
    cache.history = history

    # solve least squares problem
    γscur = view(γs, 1:history)
    ldiv!(Rcur, mul!(γscur, Qcur', _vec(dz)))

    # update next iterate
    for i in 1:history
        @.. broadcast = false z = z - γs[i] * Δz₊s[i]
    end

    nothing
end

## resize

function resize_nlsolver!(integrator::SciMLBase.DEIntegrator, i::Int)
    return resize_nlsolver!(integrator, integrator.cache, i)
end

function resize_nlsolver!(integrator::SciMLBase.DEIntegrator, cache, i::Int)
    isdefined(cache, :nlsolver) || return

    (; nlsolver) = cache

    for nls in (nlsolver isa AbstractArray ? nlsolver : (nlsolver,))
        resize!(nls, integrator, i)
        nls.alg isa NLNewton && resize!(nls.cache.linsolve, i)

        # make it reset everything since the caches changed size!
        isnewton(nls) && (nls.cache.firstcall = true)
    end

    return nothing
end

function Base.resize!(nlsolver::AbstractNLSolver, integrator, i::Int)
    resize!(nlsolver.z, i)
    resize!(nlsolver.tmp, i)
    resize!(nlsolver.ztmp, i)

    return resize!(nlsolver.cache, nlsolver, integrator, i)
end

## default: dispatch only on the cache
function Base.resize!(cache::AbstractNLSolverCache, nlsolver, integrator, i::Int)
    return Base.resize!(cache, i)
end

"""
    qrdelete!(Q, R, k)

Delete the left-most column of F = Q[:, 1:k] * R[1:k, 1:k] by updating Q and R.
Only Q[:, 1:(k-1)] and R[1:(k-1), 1:(k-1)] are valid on exit.
"""
function qrdelete!(Q::AbstractMatrix, R::AbstractMatrix, k::Int)
    n, m = size(Q)
    m == LinearAlgebra.checksquare(R) || throw(DimensionMismatch())
    1 ≤ k ≤ m || throw(ArgumentError())

    # apply Givens rotations
    for i in 2:k
        g = first(givens(R, i - 1, i, i))
        lmul!(g, R)
        rmul!(Q, g')
    end

    # move columns of R
    for j in 1:(k - 1)
        for i in 1:(k - 1)
            R[i, j] = R[i, j + 1]
        end
    end

    return Q, R
end

"""
    qradd!(Q, R, v, k)

Replace the right-most column of F = Q[:, 1:k] * R[1:k, 1:k] with v by updating Q and R.
This implementation modifies vector v as well. Only Q[:, 1:k] and R[1:k, 1:k] are valid on
exit.
"""
function qradd!(Q::AbstractMatrix, R::AbstractMatrix, v::AbstractVector, k::Int)
    n, m = size(Q)
    n == length(v) || throw(DimensionMismatch())
    m == LinearAlgebra.checksquare(R) || throw(DimensionMismatch())
    1 ≤ k ≤ m || throw(ArgumentError())

    for i in 1:(k - 1)
        q = view(Q, :, i)
        r = dot(q, v)

        R[i, k] = r
        axpy!(-r, q, v)
    end

    d = norm(v)
    R[k, k] = d
    @.. broadcast = false @view(Q[:, k]) = v / d

    return Q, R
end

function qradd!(Q::AbstractMatrix, R::AbstractMatrix, v::Number, k::Int)
    1 == LinearAlgebra.checksquare(Q) == LinearAlgebra.checksquare(R) ||
        throw(DimensionMismatch())
    k == 1 || throw(ArgumentError())

    R[1, 1] = abs(v)
    Q[1, 1] = one(v)

    return Q, R
end
