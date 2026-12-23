EnumX.@enumx DefaultSolverChoice begin
    Tsit5 = 1
    Vern7 = 2
    Rosenbrock23 = 3
    Rodas5P = 4
    FBDF = 5
    KrylovFBDF = 6
end

const NUM_NONSTIFF = 2
const NUM_STIFF = 4
const LOW_TOL = 1.0e-6
const MED_TOL = 1.0e-2
const EXTREME_TOL = 1.0e-9
const SMALLSIZE = 50
const MEDIUMSIZE = 500
const LARGESIZE = 5_000
const ILU0_PROFILE_AREA = 100_000
const STABILITY_SIZES = (alg_stability_size(Tsit5()), alg_stability_size(Vern7()))
const DEFAULTBETA2S = (
    beta2_default(Tsit5()), beta2_default(Vern7()), beta2_default(Rosenbrock23()),
    beta2_default(Rodas5P()), beta2_default(FBDF()), beta2_default(FBDF()),
)
const DEFAULTBETA1S = (
    beta1_default(Tsit5(), DEFAULTBETA2S[1]), beta1_default(Vern7(), DEFAULTBETA2S[2]),
    beta1_default(Rosenbrock23(), DEFAULTBETA2S[3]), beta1_default(
        Rodas5P(), DEFAULTBETA2S[4]
    ),
    beta1_default(FBDF(), DEFAULTBETA2S[5]), beta1_default(FBDF(), DEFAULTBETA2S[6]),
)

callbacks_exists(integrator) = !isempty(integrator.opts.callbacks)
current_nonstiff(current) = ifelse(current <= NUM_NONSTIFF, current, current - NUM_STIFF)

struct DefaultLinearSolve end

"""
    DefaultODEAlgorithm(; lazy = Val{true}(), stiffalgfirst = false, kwargs...)

Construct the automatic default ODE algorithm used when `solve` is called without
an explicit algorithm for an ODE problem.

`DefaultODEAlgorithm` starts with explicit nonstiff methods and switches to stiff
methods when stiffness is detected. It chooses among `Tsit5`, `Vern7`,
`Rosenbrock23`, `Rodas5P`, and `FBDF`. For stiff in-place systems with more than 500
states, a CPU `SparseMatrixCSC` Jacobian prototype with an identity or scalar mass
matrix selects a two-tier sparse route on `FBDF`: `SupernodalLUFactorization(;
matching = true)` up to 5,000 states for lower-fill-in patterns when available for
the scalar type, and `KrylovJL_GMRES` with an in-place MIT ILU(0) left preconditioner
and `concrete_jac = true` above 5,000 states or when the pattern has average degree
at least 4.5 nonzeros per column and column-profile area at least 100,000 (for
`Float32`, `Float64`, `ComplexF32`, or `ComplexF64` without `ForwardDiff.Dual`
wrapping). If ILU(0) encounters a missing diagonal, zero pivot, or non-finite entry,
the preconditioner falls back to the identity. Complex scalar types use these sparse
CSC routes only when an explicit `jac` callback is supplied, because sparse
automatic differentiation is disabled for complex states. Otherwise, including for a
linear-operator RHS, the default is matrix-free GMRES. For generated Jacobians, a
supplied `colorvec` or explicit `autodiff = AutoSparse(...)` selects GMRES because
the mass-matrix shift can add entries that invalidate the supplied pattern or
coloring. A generated Jacobian whose prototype stores a row in every column also
selects GMRES, since coloring then needs one RHS evaluation per state. With a `jvp`
callback and no `jac` callback, the default uses matrix-free GMRES with the supplied
Jacobian–vector product. Set `concrete_jac = false` to select the matrix-free route
with the default linear solver. For in-place problems, an explicit `linsolve` takes
precedence. Passing `linsolve = nothing` lets each stiff method select its own
linear solver. See [Default algorithm](@ref) for linear solver selection.

# Keywords

  - `lazy`: controls lazy tableau construction for `Vern7`.
  - `stiffalgfirst`: start on the stiff solver branch when `true`.
  - `kwargs...`: forwarded to the stiff solver constructors.

# Examples

```julia
using OrdinaryDiffEqDefault
using SciMLBase: ODEProblem, solve

function f!(du, u, p, t)
    du[1] = -u[1]
    return
end

prob = ODEProblem(f!, [1.0], (0.0, 1.0))
sol = solve(prob, DefaultODEAlgorithm(); reltol = 1.0e-6, abstol = 1.0e-8)
```
"""
function DefaultODEAlgorithm(;
        lazy = Val{true}(), stiffalgfirst = false, linsolve = DefaultLinearSolve(), kwargs...
    )
    nonstiff = (Tsit5(), Vern7(; lazy))
    stiff = default_stiff_algorithms(linsolve; kwargs...)
    return AutoAlgSwitch(nonstiff, stiff; stiffalgfirst)
end

function default_stiff_algorithms(linsolve; kwargs...)
    omitted = linsolve isa DefaultLinearSolve
    large_linsolve = omitted ? LinearSolve.KrylovJL_GMRES() : linsolve
    linsolve = omitted ? nothing : linsolve
    return (
        Rosenbrock23(; linsolve, kwargs...), Rodas5P(; linsolve, kwargs...), FBDF(; linsolve, kwargs...),
        FBDF(; linsolve = large_linsolve, kwargs...),
    )
end

const DefaultCompositeAlgorithm = CompositeAlgorithm{
    <:Any, <:Tuple{Tsit5, Vern7, Rosenbrock23, Rodas5P, FBDF, FBDF},
}

isdefaultalg(::DefaultCompositeAlgorithm) = true

function DiffEqBase.prepare_alg(
        alg::DefaultCompositeAlgorithm, u0, p, prob::SciMLBase.AbstractODEProblem
    )
    AS = alg.choice_function
    if !(AS isa Union{AutoSwitch, AutoSwitchCache})
        return invoke(DiffEqBase.prepare_alg, Tuple{CompositeAlgorithm, Any, Any, Any}, alg, u0, p, prob)
    end

    # `alg.algs` of a solution's `alg` is prepared for that solution's problem, while the
    # switch keeps the members as constructed.
    algs = (AS.nonstiffalg..., AS.stiffalg...)
    if prob.f.jac_prototype isa SparseMatrixCSC && u0 isa AbstractArray && length(u0) > MEDIUMSIZE
        slot = Int(DefaultSolverChoice.FBDF)
        fbdf = algs[slot]
        explicit_sparse_ad = alg_autodiff(fbdf) isa AutoSparse
        if SciMLBase.isinplace(prob) && fbdf.linsolve === nothing && algs[end].linsolve !== nothing &&
                concrete_jac(fbdf) !== false &&
                (!SciMLBase.has_jvp(prob.f) || SciMLBase.has_jac(prob.f)) &&
                has_sparse_jacobian_storage(prob.f, explicit_sparse_ad)
            linsolve = default_sparse_linsolve(u0, prob, concrete_jac(fbdf))
            if linsolve !== nothing
                remade_fbdf = linsolve isa LinearSolve.KrylovJL ?
                    remake(fbdf; linsolve, concrete_jac = true) :
                    remake(fbdf; linsolve)
                algs = (algs[1:(slot - 1)]..., remade_fbdf, algs[(slot + 1):end]...)
            end
        end
    end
    prepared_algs = map(a -> DiffEqBase.prepare_alg(a, u0, p, prob), algs)
    auto = AutoSwitch(
        AS.nonstiffalg, AS.stiffalg, AS.maxstiffstep, AS.maxnonstiffstep,
        AS.nonstifftol, AS.stifftol, AS.dtfac, AS.stiffalgfirst, AS.switch_max
    )
    return CompositeAlgorithm(prepared_algs, auto)
end

SciMLBase.supports_solve_rng(::SciMLBase.AbstractODEProblem, ::Nothing) = true
SciMLBase.supports_solve_rng(::SciMLBase.AbstractDAEProblem, ::Nothing) = true

DiffEqBase.prepare_alg(::Nothing, u0, p, ::ODEProblem) =
    DefaultODEAlgorithm(autodiff = AutoFiniteDiff())
DiffEqBase.prepare_alg(::Nothing, u0, p, ::DAEProblem) =
    DFBDF(autodiff = AutoFiniteDiff())

function SciMLBase.__init(prob::ODEProblem, ::Nothing, args...; kwargs...)
    return SciMLBase.__init(
        prob, DefaultODEAlgorithm(autodiff = AutoFiniteDiff()),
        args...; wrap = Val(false), kwargs...
    )
end
function SciMLBase.__solve(prob::ODEProblem, ::Nothing, args...; kwargs...)
    return SciMLBase.__solve(
        prob, DefaultODEAlgorithm(autodiff = AutoFiniteDiff()),
        args...; wrap = Val(false), kwargs...
    )
end

function SciMLBase.__init(prob::DAEProblem, ::Nothing, args...; kwargs...)
    return SciMLBase.__init(
        prob, DFBDF(autodiff = AutoFiniteDiff()),
        args...; wrap = Val(false), kwargs...
    )
end
function SciMLBase.__solve(prob::DAEProblem, ::Nothing, args...; kwargs...)
    return SciMLBase.__solve(
        prob, DFBDF(autodiff = AutoFiniteDiff()),
        args...; wrap = Val(false), kwargs...
    )
end

function is_stiff(integrator, alg, ntol, stol, is_stiffalg, current)
    eigen_est, dt = integrator.eigen_est, integrator.dt
    stiffness = abs(
        eigen_est * dt /
            STABILITY_SIZES[nonstiffchoice(integrator.opts.reltol)]
    ) # `abs` here is just for safety
    tol = is_stiffalg ? stol : ntol
    os = oneunit(stiffness)
    # NaN-safe form: a NaN spectral-radius estimate (e.g. 0/0 from a
    # non-smooth RHS that collapses adjacent stage states to the same value)
    # means the explicit Hairer-style estimator is degenerate. Treat that as
    # "stiff" so AutoSwitch falls back to an implicit method instead of
    # getting stuck on the explicit branch. Matches the form used by
    # `OrdinaryDiffEqCore.is_stiff`.
    bool = !(stiffness <= os * tol)

    if !bool
        integrator.alg.choice_function.successive_switches += 1
    else
        integrator.alg.choice_function.successive_switches = 0
    end

    integrator.do_error_check = (
        integrator.alg.choice_function.successive_switches >
            integrator.alg.choice_function.switch_max || !bool
    ) ||
        is_stiffalg
    return bool
end

function nonstiffchoice(reltol)
    x = if reltol < LOW_TOL
        DefaultSolverChoice.Vern7
    else
        DefaultSolverChoice.Tsit5
    end
    return Int(x)
end

function has_sparse_jacobian_storage(f, explicit_sparse_ad)
    return f.jac_prototype isa SparseMatrixCSC &&
        (f.jac !== nothing || (f.colorvec === nothing && !explicit_sparse_ad)) &&
        f.mass_matrix isa UniformScaling
end

const SUPERNODAL_MATCHING_SAFEGUARD = v"5.17.6"

# A row stored in every column shares a row with every other column, so a
# graph coloring of a generated Jacobian needs one color per state.
function has_fully_coupled_row(jac_prototype::SparseMatrixCSC)
    ncols = size(jac_prototype, 2)
    rowcounts = zeros(Int, size(jac_prototype, 1))
    for col in 1:ncols
        for k in nzrange(jac_prototype, col)
            row = rowvals(jac_prototype)[k]
            rowcounts[row] += 1
            rowcounts[row] >= ncols && return true
        end
    end
    return false
end

function use_ilu0_gmres(jac_prototype::SparseMatrixCSC)
    n = size(jac_prototype, 2)
    n > LARGESIZE && return true
    2 * nnz(jac_prototype) < 9 * n && return false
    rv = rowvals(jac_prototype)
    profile_area = Int64(0)
    @inbounds for j in 1:n
        r = nzrange(jac_prototype, j)
        isempty(r) && continue
        bw = max(abs(Int64(rv[first(r)]) - j), abs(Int64(rv[last(r)]) - j))
        profile_area += bw
        profile_area >= ILU0_PROFILE_AREA && return true
    end
    return false
end

function default_sparse_linsolve(u0, prob, concrete_jac)
    f = prob.f
    # For linear ODEFunctions, build_J_W takes the Jacobian from the RHS operator
    # rather than from the prototype.
    f isa ODEFunction && SciMLBase.islinear(f.f) && return nothing

    T = SciMLBase.value(eltype(u0))
    J = SciMLBase.value(eltype(f.jac_prototype))
    FloatTypes = Union{Float16, Float32, Float64, BigFloat}
    # SupernodalLU writes into a workspace with the same scalar type as its factors.
    T === J && T <: Union{FloatTypes, Complex{<:FloatTypes}} || return nothing
    # Generated Jacobians cannot use AutoSparse on Complex states (dense FD fallback),
    # and a row stored in every column forces one color per state.
    if f.jac === nothing && (T <: Complex || has_fully_coupled_row(f.jac_prototype))
        return nothing
    end
    M = SciMLBase.value(eltype(f.mass_matrix))
    Time = SciMLBase.value(eltype(prob.tspan))
    ILU0Types = Union{Float32, Float64, ComplexF32, ComplexF64}
    if use_ilu0_gmres(f.jac_prototype) && eltype(u0) === T && T <: ILU0Types &&
            promote_type(J, M, Time) === T
        Ti = eltype(f.jac_prototype.colptr)
        return LinearSolve.KrylovJL_GMRES(; precs = ILU0Precs{T, Ti}())
    end
    isdefined(LinearSolve, :SupernodalLUFactorization) || return nothing
    if concrete_jac === true
        promote_type(J, M, Time) === T || return nothing
    end
    # Before this release a reused analysis keeps the matching and scaling of the
    # matrix it was built on, which can lose most of the working precision.
    reuse_symbolic = pkgversion(LinearSolve) >= SUPERNODAL_MATCHING_SAFEGUARD
    return LinearSolve.SupernodalLUFactorization(; matching = true, reuse_symbolic)
end

function stiffchoice(reltol, len, f, fbdf, explicit_sparse_ad)
    sparse_direct = !SciMLBase.isinplace(f) || fbdf.linsolve !== nothing
    x = if len > MEDIUMSIZE &&
            (concrete_jac(fbdf) === false || !sparse_direct || !has_sparse_jacobian_storage(f, explicit_sparse_ad))
        DefaultSolverChoice.KrylovFBDF
    elseif len > SMALLSIZE
        DefaultSolverChoice.FBDF
    else
        if reltol < LOW_TOL || !_is_identity_massmatrix(f.mass_matrix)
            DefaultSolverChoice.Rodas5P
        else
            DefaultSolverChoice.Rosenbrock23
        end
    end
    return Int(x)
end

function default_autoswitch(AS::AutoSwitchCache, integrator)
    len = length(integrator.u)
    reltol = integrator.opts.reltol
    slot = Int(DefaultSolverChoice.FBDF)
    fbdf = integrator.alg.algs[slot]
    configured_fbdf = AS.stiffalg[slot - NUM_NONSTIFF]
    explicit_sparse_ad = configured_fbdf.linsolve === nothing &&
        alg_autodiff(configured_fbdf) isa AutoSparse

    # Choose the starting method
    if AS.current == 0
        # A mass-matrix problem starts on the stiff branch and is never switched (see
        # below), so record that in `is_stiffalg`, as `stiffalgfirst` does. The stiffness
        # test and the `do_error_check` gate read it: left `false`, every step on which the
        # test reported stiffness turned off `check_error!` (`maxiters`, `dtmin`, NaN `dt`,
        # `unstable_check`) for that step.
        AS.is_stiffalg = AS.stiffalgfirst ||
            !_is_identity_massmatrix(integrator.f.mass_matrix)
        AS.current = if AS.is_stiffalg
            stiffchoice(reltol, len, integrator.f, fbdf, explicit_sparse_ad)
        else
            nonstiffchoice(reltol)
        end
        return AS.current
    end

    dt = integrator.dt
    # Successive stiffness test positives are counted by a positive integer,
    # and successive stiffness test negatives are counted by a negative integer
    AS.count = is_stiff(
            integrator, AS.nonstiffalg, AS.nonstifftol, AS.stifftol,
            AS.is_stiffalg, AS.current
        ) ?
        AS.count < 0 ? 1 : AS.count + 1 :
        AS.count > 0 ? -1 : AS.count - 1
    if !_is_identity_massmatrix(integrator.f.mass_matrix)
        #don't change anything
    elseif (!AS.is_stiffalg && AS.count > AS.maxstiffstep)
        integrator.dt = dt * AS.dtfac
        AS.is_stiffalg = true
        AS.current = stiffchoice(reltol, len, integrator.f, fbdf, explicit_sparse_ad)
    elseif (AS.is_stiffalg && AS.count < -AS.maxnonstiffstep)
        integrator.dt = dt / AS.dtfac
        AS.is_stiffalg = false
        AS.current = nonstiffchoice(reltol)
    end
    return AS.current
end

is_mass_matrix_alg(::DefaultCompositeAlgorithm) = true

"""
    DefaultImplicitODEAlgorithm(; lazy = Val{true}(), stol = 0, ntol = Inf, kwargs...)

Construct the default ODE algorithm with the stiff branch selected first.

This is useful when a problem is expected to be stiff but can still benefit from
automatic switching. The nonstiff branch contains `Tsit5` and `Vern7`; the stiff
branch contains `Rosenbrock23`, `Rodas5P`, and `FBDF` variants.
Above 500 states, a CPU CSC Jacobian prototype with an identity or scalar mass
matrix selects a two-tier sparse route for `FBDF`: `SupernodalLUFactorization(;
matching = true)` up to 5,000 states for lower-fill-in patterns, and
`KrylovJL_GMRES` with an in-place MIT ILU(0) left preconditioner and
`concrete_jac = true` above 5,000 states or when the pattern has average degree at
least 4.5 nonzeros per column and column-profile area at least 100,000 (for
`Float32`, `Float64`, `ComplexF32`, or `ComplexF64` without `ForwardDiff.Dual`
wrapping). If ILU(0) encounters a missing diagonal, zero pivot, or non-finite entry,
the preconditioner falls back to the identity. Complex scalar types use these sparse
CSC routes only when an explicit `jac` callback is supplied. A linear RHS operator
uses matrix-free GMRES by default.
For large CSC systems with generated Jacobians, a supplied `colorvec` or explicit
`autodiff = AutoSparse(...)` selects GMRES because the mass-matrix shift can add
entries that invalidate the supplied pattern or coloring; a prototype with a row
stored in every column also selects GMRES, since coloring then needs one RHS
evaluation per state. With a `jvp` callback and no `jac` callback, the default
uses matrix-free GMRES with the supplied Jacobian–vector product. An explicit
`linsolve` takes precedence for in-place problems. Passing `linsolve = nothing`
lets each stiff method select its own linear solver.
See [Default algorithm](@ref) for linear solver selection.

# Keywords

  - `lazy`: controls lazy tableau construction for `Vern7`.
  - `stol`: stiffness-detection tolerance passed as `stifftol`.
  - `ntol`: nonstiff-detection tolerance passed as `nonstifftol`.
  - `concrete_jac`: set to `false` to use matrix-free GMRES for in-place systems
    above 500 states with the default linear solver, even with a compatible
    sparse Jacobian prototype.
  - `kwargs...`: forwarded to the stiff solver constructors.

# Examples

```julia
using OrdinaryDiffEqDefault
using SciMLBase: ODEProblem, solve

function f!(du, u, p, t)
    du[1] = -1000u[1]
    return
end

prob = ODEProblem(f!, [1.0], (0.0, 1.0))
sol = solve(prob, DefaultImplicitODEAlgorithm(); reltol = 1.0e-8, abstol = 1.0e-10)
```
"""
function DefaultImplicitODEAlgorithm(;
        lazy = Val{true}(), stol = 0, ntol = Inf, linsolve = DefaultLinearSolve(), kwargs...
    )
    nonstiff = (Tsit5(), Vern7(; lazy))
    stiff = default_stiff_algorithms(linsolve; kwargs...)
    return AutoAlgSwitch(
        nonstiff, stiff; stiffalgfirst = true, stifftol = stol, nonstifftol = ntol
    )
end
