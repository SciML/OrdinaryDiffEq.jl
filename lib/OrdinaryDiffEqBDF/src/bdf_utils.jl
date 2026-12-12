@inline function U!(k, U)
    @inbounds for r in 1:k
        U[1, r] = -r
        for j in 2:k
            U[j, r] = U[j - 1, r] * ((j - 1) - r) / j
        end
    end
    return nothing
end

function R!(k, ρ, cache)
    (; R) = cache
    @inbounds for r in 1:k
        R[1, r] = -r * ρ
        for j in 2:k
            R[j, r] = R[j - 1, r] * ((j - 1) - r * ρ) / j
        end
    end
    return nothing
end

# This functions takes help of D2 array to create backward differences array D
# Ith row of D2 keeps Ith order backward differences (∇ⁱyₙ)

function backward_diff!(cache::OrdinaryDiffEqMutableCache, D, D2, k, flag = true)
    flag && copyto!(D[1], D2[1, 1])
    for i in 2:k
        for j in 1:(k - i + 1)
            @.. broadcast = false D2[i, j] = D2[i - 1, j] - D2[i - 1, j + 1]
        end
        flag && copyto!(D[i], D2[i, 1])
    end
    return
end

function backward_diff!(cache::OrdinaryDiffEqConstantCache, D, D2, k, flag = true)
    flag && (D[1] = D2[1, 1])
    for i in 2:k
        for j in 1:(k - i + 1)
            D2[i, j] = D2[i - 1, j] - D2[i - 1, j + 1]
        end
        flag && (D[i] = D2[i, 1])
    end
    return
end

# this function updates backward difference array D when stepsize gets change
# Formula -> D = D * (R * U)
# and it is taken from the paper -
# Implementation of an Adaptive BDF2 Formula and Comparison with the MATLAB Ode15s paper
# E. Alberdi Celaya, J. J. Anza Aguirrezabala, and P. Chatzipantelidis
function reinterpolate_history!(cache::OrdinaryDiffEqMutableCache, D, R, k)
    (; tmp) = cache.nlsolver
    fill!(tmp, zero(eltype(D[1])))
    for j in 1:k
        for k in 1:k
            @. tmp += D[k] * R[k, j]
        end
        D[j] .= tmp
        fill!(tmp, zero(eltype(tmp)))
    end
    return
end

function reinterpolate_history!(cache::OrdinaryDiffEqConstantCache, D, R, k)
    tmp = zero(D[1])
    for j in 1:k
        for k in 1:k
            tmp += D[k] * R[k, j]
        end
        D[j] = tmp
    end
    return
end

function _make_bdf_coeffs_fbdf()
    Rat = Rational{Int64}
    return Rat[
        1 -1 0 0 0 0;
        3 // 2 -2 1 // 2 0 0 0;
        11 // 6 -3 3 // 2 -1 // 3 0 0;
        25 // 12 -4 3 -4 // 3 1 // 4 0;
        137 // 60 -5 5 -10 // 3 5 // 4 -1 // 5
    ]
end

function _make_bdf_coeffs_dfbdf()
    Rat = Rational{Int64}
    return Rat[
        1 -1 0 0 0 0;
        2 // 3 -4 // 3 1 // 3 0 0 0;
        6 // 11 -18 // 11 9 // 11 -2 // 11 0 0;
        12 // 25 -48 // 25 36 // 25 -16 // 25 3 // 25 0;
        60 // 137 -300 // 137 300 // 137 -200 // 137 75 // 137 -12 // 137
    ]
end

function calc_R!(R, ρ, k)
    fill!(R, zero(eltype(R)))
    @inbounds for r in 1:k
        R[1, r] = -r * ρ
        for j in 2:k
            R[j, r] = R[j - 1, r] * ((j - 1) - r * ρ) / j
        end
    end
    return R
end

function calc_R(ρ, k, ::Val{N}) where {N}
    R = zeros(typeof(ρ), N, N)
    return calc_R!(R, ρ, k)
end

function update_D!(D, dd, k)
    if dd isa AbstractArray && ArrayInterface.ismutable(dd)
        @.. broadcast = false D[k + 2] = dd - D[k + 1]
        @.. broadcast = false D[k + 1] = dd
        for i in k:-1:1
            @.. broadcast = false D[i] = D[i] + D[i + 1]
        end
    else
        D[k + 2] = dd - D[k + 1]
        D[k + 1] = dd
        for i in k:-1:1
            D[i] = D[i] + D[i + 1]
        end
    end
    return nothing
end

const γₖ = ntuple(k -> sum(Int64(1) // j for j in 1:k), 6)

# SBDF uses fixed-coefficient formulas that assume uniformly spaced history, so a
# genuine dt change restarts at first order (#4329). The final step is clipped to
# land on tspan[2], so a 1-ulp perturbation of the end time changes dt by ~eps(t);
# an exact `dt != dtprev` check mistakes that roundoff for a step-size change and
# pays a full O(dt^2) first-order step (#4573). Tolerate differences within the
# same 100*eps(t) window `modify_dt_for_tstops!` uses when clipping to a tstop.
@inline function _sbdf_dt_changed(dt, dtprev, t)
    dt == dtprev && return false
    if t isa AbstractFloat && isfinite(t)
        tdt = t + dt
        isfinite(tdt) || return true
        tol = 100 * eps(float(max(abs(t), abs(tdt)) / oneunit(t))) * oneunit(t)
        return abs(dt - dtprev) > tol
    else
        return true
    end
end

# A mass-matrix step that ends on a tstop can straddle a jump in the algebraic
# equations, e.g. an input that switches at the tstop. The variables the jump moves
# then carry it in their predictor-corrector difference, which does not shrink with
# dt, so every retry shrinks and stops short of the tstop.
#
# Solving the same step with `f` evaluated just before the tstop gives its left
# limit `uleft`. The step is judged without the error of the algebraic variables in
# which `u` and `uleft` differ, provided that `uleft` passes the full error test and
# an algebraic equation is discontinuous at the tstop. `error_coeff` is the method's
# error estimate per unit of `uleft - predictor`.
#
# Only a diagonal mass matrix matches algebraic variables with algebraic equations
# (`get_differential_vars`); any other structure keeps the full error test.
#
# Returns `(moved, uleft)` for such a step and `nothing` otherwise.
function _algebraic_jump_at_tstop(integrator, cache, u, predictor, error_coeff, repeat_step)
    OrdinaryDiffEqCore.get_EEst(integrator) > 1 || return nothing
    _step_reaches_tstop(integrator) || return nothing
    ArrayInterface.fast_scalar_indexing(u) || return nothing
    ArrayInterface.ismutable(u) && eltype(u) <: AbstractFloat || return nothing
    (; t, dt, tdir, uprev) = integrator
    t isa AbstractFloat || return nothing
    differential = OrdinaryDiffEqCore.get_differential_vars(integrator.f, u)
    differential isa AbstractArray || return nothing
    algebraic = .!differential
    any(algebraic) || return nothing

    tstop = tdir * SciMLBase.first_tstop(integrator)
    tleft = tdir > 0 ? prevfloat(min(t + dt, tstop)) : nextfloat(max(t + dt, tstop))
    uleft = _solve_step_at(integrator, cache, predictor, tleft, repeat_step)
    uleft === nothing && return nothing

    (; abstol, reltol) = integrator.opts
    moved = @. algebraic & (abs(u - uleft) > abstol + reltol * max(abs(uprev), abs(u)))
    any(moved) || return nothing
    err = @. error_coeff * (uleft - predictor)
    _bdf_error_norm(err, nothing, uprev, uleft, integrator) <= 1 || return nothing
    _algebraic_equation_jumps(integrator, uleft, algebraic, tleft) || return nothing
    return moved, uleft
end

# The step's nonlinear solve with `f` evaluated at `tstage`, leaving the solver's
# convergence history as the step's own solve did. `nothing` if it fails.
function _solve_step_at(integrator, cache, predictor, tstage, repeat_step)
    (; nlsolver) = cache
    (; t, dt, tdir, force_stepfail) = integrator
    (; c, ηold, status, nfails, prev_θ) = nlsolver
    cstage = (tstage - t) / dt
    # The solver computes `t + c * dt`, which can round past `tstage`.
    decrement = eps(cstage)
    while tdir * muladd(cstage, dt, t) > tdir * tstage
        cstage -= decrement
        decrement *= 2
    end
    nlsolver.c = cstage
    if integrator isa SciMLBase.DEIntegrator{<:Any, true}
        copyto!(nlsolver.z, predictor)
    else
        nlsolver.z = copy(predictor)
    end
    z = nlsolve!(nlsolver, integrator, cache, repeat_step)
    solution = nlsolvefail(nlsolver) ? nothing : copy(z)
    nlsolver.c, nlsolver.ηold, nlsolver.status = c, ηold, status
    nlsolver.nfails, nlsolver.prev_θ = nfails, prev_θ
    integrator.force_stepfail = force_stepfail
    return solution
end

# Whether an algebraic equation changes between `tleft` and the end of the step by
# far more than over the preceding interval of the same length.
function _algebraic_equation_jumps(integrator, uleft, algebraic, tleft)
    (; t, dt, p, f) = integrator
    tend = t + dt
    before = _eval_rhs(integrator, f, uleft, p, tleft - (tend - tleft))
    left = _eval_rhs(integrator, f, uleft, p, tleft)
    right = _eval_rhs(integrator, f, uleft, p, tend)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 3)
    return any(eachindex(left, algebraic)) do i
        algebraic[i] &&
            abs(right[i] - left[i]) > 100 * (abs(left[i] - before[i]) + abs(left[i]))
    end
end

function _eval_rhs(integrator, f, u, p, t)
    SciMLBase.isinplace(f) || return f(u, p, t)
    du = similar(integrator.fsalfirst)
    f(du, u, p, t)
    return du
end

_jump_landing_accepted(integrator, cache) = cache.restart_at_tstop && integrator.accept_step

# Whether the current step ends on the next tstop, within the rounding window
# `modify_dt_for_tstops!` uses when it shortens a step onto a tstop.
function _step_reaches_tstop(integrator)
    SciMLBase.has_tstop(integrator) || return false
    (; t, dt, tdir) = integrator
    tstop = SciMLBase.first_tstop(integrator)
    tol = if t isa AbstractFloat && isfinite(t) && isfinite(tstop)
        100 * eps(float(max(abs(t), abs(tstop)) / oneunit(t))) * oneunit(t)
    else
        zero(t)
    end
    return tdir * (t + dt) >= tstop - tol
end

# A landing polynomial ends at the left limit in the moved variables; the accepted
# state at the tstop contains the post-jump constraint value.
function _bdf_interpolation_endpoint(u, uleft, moved)
    return @. ifelse(moved, uleft, u)
end

# QNDF's backward differences for the polynomial that ends at `endpoint`, from the
# differences `D` that built the predictor.
function _qndf_differences(endpoint, uprev, D, order)
    differences = [endpoint - uprev]
    for j in 1:(order - 1)
        push!(differences, differences[j] - D[j])
    end
    return differences
end

@inline function _bdf_error_norm!(atmp, buf, err, algebraic_rows, uprev, u, integrator)
    t = integrator.t
    (; abstol, reltol, internalnorm) = integrator.opts
    if algebraic_rows === nothing
        calculate_residuals!(atmp, err, uprev, u, abstol, reltol, internalnorm, t)
    else
        @.. broadcast = false buf = ifelse(algebraic_rows, zero(err), err)
        calculate_residuals!(atmp, buf, uprev, u, abstol, reltol, internalnorm, t)
    end
    return internalnorm(atmp, t)
end

@inline function _bdf_error_norm(err, algebraic_rows, uprev, u, integrator)
    t = integrator.t
    (; abstol, reltol, internalnorm) = integrator.opts
    e = algebraic_rows === nothing ? err : @. ifelse(algebraic_rows, zero(err), err)
    return internalnorm(calculate_residuals(e, uprev, u, abstol, reltol, internalnorm, t), t)
end

error_constant(integrator, alg::QNDF, k) = qndf_error_constant(alg, integrator.cache.γₖ, k)

qndf_error_constant(alg::QNDF, γₖ, k) = alg.kappa[k] * γₖ[k] + inv(k + 1)

#This code refers to https://epubs.siam.org/doi/abs/10.1137/S0036144596322507
#Compute all derivatives through k of the polynomials of k+1 points

# In-place version: writes into pre-allocated matrix c
function calc_finite_difference_weights!(c, ts, t, order)
    fill!(c, zero(eltype(c)))
    c1 = one(t)
    c4 = ts[1] - t
    c[1, 1] = one(t)
    for i in 2:(order + 1)
        c2 = one(t)
        c5 = c4
        c4 = ts[i] - t
        @inbounds for j in 1:(i - 1)
            c3 = ts[i] - ts[j]
            c2 *= c3
            if j == i - 1
                for k in i:-1:2
                    c[i, k] = c1 * ((k - 1) * c[i - 1, k - 1] - c5 * c[i - 1, k]) / c2
                end
                c[i, 1] = zero(t)
            end
            for k in i:-1:2
                c[j, k] = (c4 * c[j, k] - (k - 1) * c[j, k - 1]) / c3
            end
            c[j, 1] = zero(t)
        end
        c1 = c2
    end
    return c
end

function calc_finite_difference_weights(ts, t, order, ::Val{N}) where {N}
    max_order = N
    c = zeros(eltype(ts), max_order + 1, max_order + 1)
    calc_finite_difference_weights!(c, ts, t, order)
    return c
end

function reinitFBDF!(integrator, cache, restart = integrator.derivative_discontinuity)
    # This function is used to initialize arrays that store past history information.
    # It will be used in the first-time step advancing and event handling.
    (;
        consfailcnt, ts, u_history, u_corrector, iters_from_event,
        order,
    ) = cache
    (; t, dt, uprev) = integrator

    if restart
        order = cache.order = 1
        consfailcnt = cache.consfailcnt = cache.nconsteps = 0
        cache.qwait = 3 # order + 2, matching nconsteps >= order + 2 for failure-free runs
        iters_from_event = cache.iters_from_event = 0
        if hasproperty(cache, :stald)
            stald_reset!(cache.stald)
        end

        fill!(ts, zero(eltype(ts)))
        for h in u_history
            if h isa AbstractArray && ArrayInterface.ismutable(h)
                fill!(h, zero(eltype(h)))
            end
        end
        for h in u_corrector
            if h isa AbstractArray && ArrayInterface.ismutable(h)
                fill!(h, zero(eltype(h)))
            end
        end
    end

    if uprev isa AbstractArray && ArrayInterface.ismutable(uprev)
        if iters_from_event == 0
            ts[1] = t
            copyto!(u_history[1], uprev)
        elseif iters_from_event == 1 && t != ts[1]
            ts[2] = ts[1]
            ts[1] = t
            copyto!(u_history[2], u_history[1])
            copyto!(u_history[1], uprev)
        elseif consfailcnt == 0 && t != ts[1]
            for i in (order + 2):-1:2
                ts[i] = ts[i - 1]
                copyto!(u_history[i], u_history[i - 1])
            end
            ts[1] = t
            copyto!(u_history[1], uprev)
        end
    else
        if iters_from_event == 0
            ts[1] = t
            u_history[1] = uprev
        elseif iters_from_event == 1 && t != ts[1]
            ts[2] = ts[1]
            ts[1] = t
            u_history[2] = u_history[1]
            u_history[1] = uprev
        elseif consfailcnt == 0 && t != ts[1]
            for i in (order + 2):-1:2
                ts[i] = ts[i - 1]
                u_history[i] = u_history[i - 1]
            end
            ts[1] = t
            u_history[1] = uprev
        end
    end
    return nothing
end

####################################################################
# Chebyshev reference nodes and barycentric weights for FBDF/DFBDF
# dense output. Lagrange interpolation is resampled at these fixed
# nodes during the step (calck block), then evaluated at arbitrary
# Θ during post-solve interpolation using the barycentric formula.
#
# Chebyshev nodes of the first kind on [0,1]:
#   xi_j = (1 + cos((2j-1)π/(2n))) / 2,  j = 1,...,n
#
# Barycentric weights (type 2):
#   w_j = (-1)^(j-1) * sin((2j-1)π/(2n))
#
# These are compile-time constants; no GPU scalar indexing.
####################################################################

const _CHEB_NODES = ntuple(
    n -> ntuple(j -> (1 + cospi((2j - 1) / (2n))) / 2, n), 6
)

const _BARY_WEIGHTS = ntuple(
    n -> ntuple(j -> (-1)^(j - 1) * sinpi((2j - 1) / (2n)), n), 6
)

# Evaluate Lagrange basis L_j(xi) for *actual* (variable) theta nodes.
# All arguments are scalars. Used only in calck/addsteps to resample
# the original interpolant at fixed Chebyshev reference nodes.
@inline function _lagrange_basis_scalar(xi, j, thetas, n)
    theta_j = thetas[j]
    L = one(xi)
    for m in 1:n
        m == j && continue
        L *= (xi - thetas[m]) / (theta_j - thetas[m])
    end
    return L
end

# Evaluate Lagrange interpolant through (thetas[j], values[j]) at scalar xi.
# thetas are scalars, values can be arrays. Out-of-place (allocating).
function _eval_lagrange_oop(xi, thetas, values, n)
    L1 = _lagrange_basis_scalar(xi, 1, thetas, n)
    out = values[1] isa Number ? L1 * values[1] : @.. L1 * values[1]
    for j in 2:n
        Lj = _lagrange_basis_scalar(xi, j, thetas, n)
        if values[1] isa Number
            out += Lj * values[j]
        else
            out = @.. out + Lj * values[j]
        end
    end
    return out
end

# In-place variant: overwrites `out`.
function _eval_lagrange_iip!(out, xi, thetas, values, n)
    L1 = _lagrange_basis_scalar(xi, 1, thetas, n)
    @.. broadcast = false out = L1 * values[1]
    for j in 2:n
        Lj = _lagrange_basis_scalar(xi, j, thetas, n)
        @.. broadcast = false out = out + Lj * values[j]
    end
    return out
end

# Resample: evaluate the Lagrange interpolant defined by
# (thetas[j], values[j]) at fixed Chebyshev reference nodes,
# writing k[i] = p(xi_i). Out-of-place.
function _resample_at_chebyshev!(k, values, thetas, n)
    nodes = _CHEB_NODES[n]
    for i in 1:n
        xi = nodes[i]
        L1 = _lagrange_basis_scalar(xi, 1, thetas, n)
        if values[1] isa Number
            k[i] = L1 * values[1]
            for j in 2:n
                Lj = _lagrange_basis_scalar(xi, j, thetas, n)
                k[i] += Lj * values[j]
            end
        else
            k[i] = @.. L1 * values[1]
            for j in 2:n
                Lj = _lagrange_basis_scalar(xi, j, thetas, n)
                k[i] = @.. k[i] + Lj * values[j]
            end
        end
    end
    return
end

# In-place variant: reads from k[1..n] (the original values),
# copies to scratch[1..n], then writes resampled values back to k[1..n].
function _resample_at_chebyshev_iip!(k, thetas, n, scratch)
    for j in 1:n
        copyto!(scratch[j], k[j])
    end
    nodes = _CHEB_NODES[n]
    for i in 1:n
        xi = nodes[i]
        L1 = _lagrange_basis_scalar(xi, 1, thetas, n)
        @.. broadcast = false k[i] = L1 * scratch[1]
        for j in 2:n
            Lj = _lagrange_basis_scalar(xi, j, thetas, n)
            @.. broadcast = false k[i] = k[i] + Lj * scratch[j]
        end
    end
    return
end

# Direct in-place resampling: writes Chebyshev-resampled values to k[1..n]
# using u (step endpoint) and u_history[1..n-1] (past solution values) as
# sources, without requiring a scratch buffer.  This avoids type mismatches
# during ForwardDiff AD where k has Dual element types but pre-allocated
# scratch buffers are Float64.
function _resample_at_chebyshev_direct_iip!(k, u, u_history, thetas, n)
    nodes = _CHEB_NODES[n]
    for i in 1:n
        xi = nodes[i]
        L1 = _lagrange_basis_scalar(xi, 1, thetas, n)
        @.. broadcast = false k[i] = L1 * u
        for j in 2:n
            Lj = _lagrange_basis_scalar(xi, j, thetas, n)
            @.. broadcast = false k[i] = k[i] + Lj * u_history[j - 1]
        end
    end
    return
end

function estimate_terk!(integrator, cache, k, ::Val{max_order}) where {max_order}
    #calculate hᵏ⁻¹yᵏ⁻¹
    (; ts_tmp, terk_tmp, u_history, fd_weights) = cache
    (; t, dt, u) = integrator
    calc_finite_difference_weights!(fd_weights, ts_tmp, t + dt, k - 1)
    @.. broadcast = false terk_tmp = fd_weights[1, k] * u
    for i in 2:k
        @.. broadcast = false terk_tmp += fd_weights[i, k] * u_history[i - 1]
    end
    return @.. broadcast = false terk_tmp *= abs(dt^(k - 1))
end

function estimate_terk(integrator, cache, k, ::Val{max_order}, u) where {max_order}
    (; ts_tmp, u_history, fd_weights) = cache
    (; t, dt) = integrator
    calc_finite_difference_weights!(fd_weights, ts_tmp, t + dt, k - 1)
    terk = @.. broadcast = false fd_weights[1, k] * u
    #@show terk,fd_weights[1,k+1]
    if u isa Number
        for i in 2:k
            terk += fd_weights[i, k] * u_history[i - 1]
        end
        terk *= abs(dt^(k - 1))
    else
        if ArrayInterface.ismutable(terk)
            for i in 2:k
                @.. broadcast = false terk += fd_weights[i, k] * u_history[i - 1]
            end
        else
            for i in 2:k
                terk = @. terk + fd_weights[i, k] * u_history[i - 1]
            end
        end
        terk = @.. broadcast = false terk * abs(dt^(k - 1))
    end
    return terk
end

# Divided-difference filters and residual estimates (DeCaria et al., arXiv:1810.06670).

"""
    backdiff!(c, D, ts, n)

Tabulate divided-difference coefficients for the ascending time points `ts[1:n]`.
On return `c[q + 1, i]` is the coefficient of the solution value at `ts[i]` in the
`q`-th divided difference over the newest `q + 1` points,

    δ^q y = Σᵢ c[q + 1, i] * y(ts[i]),   q = 0, …, n - 1.

`D` is an `n × n` workspace. Both `c` and `D` may be larger than `n × n`; only the
leading block is touched.
"""
function backdiff!(c, D, ts, n)
    T = eltype(c)
    @inbounds for j in 1:n, i in 1:n
        D[j, i] = ifelse(i == n + 1 - j, one(T), zero(T))
    end
    @inbounds for i in 1:n
        c[1, i] = D[1, i]
    end
    @inbounds for q in 1:(n - 1)
        for j in 1:(n - q)
            denom = ts[n + 1 - j] - ts[n + 1 - j - q]
            for i in 1:n
                D[j, i] = (D[j, i] - D[j + 1, i]) / denom
            end
        end
        for i in 1:n
            c[q + 1, i] = D[1, i]
        end
    end
    return c
end

"""
    bdf3stab_coeff(c, n, µ = 9 // 125)

Weight of the BDF3-Stab filter step `y² = y³ + weight * δ³y³` (equation 3.16 of
DeCaria et al., arXiv:1810.06670v1), given a divided-difference table `c` from
[`backdiff!`](@ref) over `n ≥ 4` ascending time points.

`µ = 9/125` is the G-stability-optimal constant of the paper, which makes the
resulting order-2 method A-stable where BDF3 is only α-stable.
"""
bdf3stab_coeff(c, n, µ = 9 // 125) = µ / c[4, n]

# ts_asc[1:n] = [ts[n-1], …, ts[1], tdt], i.e. the cache history in ascending
# order with the point being solved for appended.
function _filt_fill_ts_asc!(ts_asc, ts, tdt, n)
    @inbounds for i in 1:(n - 1)
        ts_asc[i] = ts[n - i]
    end
    @inbounds ts_asc[n] = tdt
    return ts_asc
end

# δ = Σᵢ c[row, i] · y(ts_asc[i]), where `y` is the value at the newest point and
# the older ones come from `u_history` (which is ordered newest-first).
function _filt_divided_diff(c, row, n, y, u_history)
    if y isa Number
        δ = c[row, n] * y
        for i in 1:(n - 1)
            δ += c[row, i] * u_history[n - i]
        end
        return δ
    end
    δ = @.. broadcast = false c[row, n] * y
    for i in 1:(n - 1)
        δ = @.. broadcast = false δ + c[row, i] * u_history[n - i]
    end
    return δ
end

function _filt_divided_diff!(δ, c, row, n, y, u_history)
    @.. broadcast = false δ = c[row, n] * y
    for i in 1:(n - 1)
        @.. broadcast = false δ = δ + c[row, i] * u_history[n - i]
    end
    return δ
end

# Residual of the higher-order BDF formula, used as a defect estimate after
# scaling by its leading coefficient.
function _filt_bdf_residual(α_bar, n, y, u_history, fy)
    if y isa Number
        res = α_bar[n] * y
        for i in 1:(n - 1)
            res += α_bar[i] * u_history[n - i]
        end
        return res - fy
    end
    res = @.. broadcast = false α_bar[n] * y
    for i in 1:(n - 1)
        res = @.. broadcast = false res + α_bar[i] * u_history[n - i]
    end
    return @.. broadcast = false res - fy
end

function _filt_bdf_residual!(res, α_bar, n, y, u_history, fy)
    @.. broadcast = false res = α_bar[n] * y
    for i in 1:(n - 1)
        @.. broadcast = false res = res + α_bar[i] * u_history[n - i]
    end
    @.. broadcast = false res = res - fy
    return res
end

# Cancel the fixed-coefficient solve's error on a monic polynomial of degree
# k+1. Its history interpolant is θ^(k+1) - ∏ⱼ(θ-θⱼ), with θ=(t-tdt)/dt.
function _fbdf_filter_weight(c, ts, n, k, dt, bdf_coeffs)
    defect = zero(eltype(ts))
    for i in 1:k
        θ = -i
        product = one(eltype(ts))
        for j in 1:(n - 1)
            product *= θ - (ts[j] - ts[n]) / dt
        end
        defect -= bdf_coeffs[k, i + 1] * (θ^(k + 1) - product)
    end
    error = defect * dt^(k + 1) / bdf_coeffs[k, 1]
    return error / (1 + c[n, n] * error)
end

function _filt_bdf_coefficients!(α_bar, c, ts, n, p)
    for i in 1:n
        α_bar[i] = zero(eltype(α_bar))
        prefactor = one(eltype(α_bar))
        for j in 1:p
            α_bar[i] += prefactor * c[j + 1, i]
            prefactor *= ts[n] - ts[n - j]
        end
    end
    return α_bar
end

@inline function _filt_step_ratio(est, p)
    iszero(est) && return oftype(est, Inf)
    isfinite(est) && est > 0 || return zero(est)
    return est^(-1 / (p + 1))
end

function _fbdf_select_filter!(integrator, cache, k, max_order, err, err_hi, err_lo)
    order = k
    estimate = err
    ratio = _filt_step_ratio(err, k)
    if k == 3 && _filt_step_ratio(err_lo, 2) > ratio
        order = 2
        estimate = err_lo
        ratio = _filt_step_ratio(err_lo, 2)
    end
    if k < max_order && cache.qwait == 0 && _filt_step_ratio(err_hi, k + 1) > ratio
        order = k + 1
        estimate = err_hi
    end
    cache.filter_order = order
    OrdinaryDiffEqCore.set_EEst!(integrator, estimate)
    return order
end

# NordsieckBDF scales the Newton increment by the test quantity tq[2], which puts
# it in the units of the local error test, so `NLNewton(κ = …)` means CVODE's
# NLSCOEF.
error_constant(integrator, alg::NordsieckBDFAlgs, k) = integrator.cache.tq[2]

function _fbdf_finish_fixed_step!(integrator, cache)
    if cache.time_filter && !integrator.opts.adaptive
        cache.prev_order = cache.order
        cache.order = max(cache.order, cache.filter_order)
        cache.iters_from_event += 1
        cache.nconsteps += 1
        cache.consfailcnt = 0
    end
    return nothing
end

function reset_qndf1_history!(integrator, cache)
    cache.dtₙ₋₁ = zero(cache.dtₙ₋₁)
    if cache isa QNDF1Cache
        copyto!(cache.uprev2, integrator.uprev)
        recursivefill!(cache.D, false)
        recursivefill!(cache.D2, false)
    else
        cache.uprev2 = copy(integrator.uprev)
        for D in (cache.D, cache.D2), i in eachindex(D)
            D[i] = zero(integrator.uprev)
        end
    end
    return nothing
end

function reset_qndf_history!(cache)
    cache.restart_at_tstop = false
    cache.order = 1
    cache.prevorder = 1
    cache.dtprev = one(cache.dtprev)
    cache.nconsteps = 0
    cache.consfailcnt = 0
    cache.EEst1 = one(cache.EEst1)
    cache.EEst2 = one(cache.EEst2)
    for D in (cache.D, cache.prevD), i in eachindex(D)
        if cache isa QNDFCache
            recursivefill!(D[i], false)
        else
            D[i] = zero(D[i])
        end
    end
    return nothing
end

function reset_qndf2_history!(integrator, cache)
    # Anchor attempt counting so the next `perform_step!` sees `cnt == 1` (BDF1
    # startup). Mid-solve, `iter` already counts the current attempt, so subtract
    # one; before the first step `iter` is 0.
    cache.iter_at_event = max(integrator.iter - 1, 0)
    cache.success_iter_at_event = integrator.success_iter
    return clear_qndf2_history!(integrator, cache)
end

function clear_qndf2_history!(integrator, cache)
    cache.dtₙ₋₁ = zero(integrator.dt)
    cache.dtₙ₋₂ = zero(integrator.dt)
    if cache isa QNDF2Cache
        copyto!(cache.uprev2, integrator.uprev)
        copyto!(cache.uprev3, integrator.uprev)
        recursivefill!(cache.D, false)
        recursivefill!(cache.D2, false)
    else
        cache.uprev2 = copy(integrator.uprev)
        cache.uprev3 = copy(integrator.uprev)
        for D in (cache.D, cache.D2), i in eachindex(D)
            D[i] = zero(integrator.uprev)
        end
    end
    return nothing
end
