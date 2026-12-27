import OrdinaryDiffEqTaylorSeries: build_polynomial_bundles, build_stage_bundles,
    cacheable_taylor_parameters, same_taylor_parameters, taylor_parameter_snapshot

# The polynomial kernels evaluate weighted sums of a Taylor jet. polynomial_prev
# forms the explicit side and predictor. polynomial_iter forms the implicit side
# and error polynomial. polynomial_jac and polynomial_check also write ∂c_k/∂u
# for k = 1:Q and k = 1, respectively (degree P for μ-Taylor).
# stage_values writes the jet of f along the free stages. stage_jac also writes f_u.
@cache mutable struct ImplicitTaylorCache{
        T, uType, tType, stageTimeType, jacobianType, jacobianStackType, rowBufferType, uIntermediateType,
        rateType, uNoUnitsType, F1, F2, Tol, FN, stageType, stageVecType, JT, SF, RHS, Parameters,
    } <:
    OrdinaryDiffEqMutableCache
    μ::T
    t::tType               # start time of the current step
    polynomial_prev::FunctionWrapper{Nothing, Tuple{uIntermediateType, uIntermediateType, uIntermediateType, uIntermediateType, stageTimeType, stageTimeType}}
    polynomial_iter::FunctionWrapper{Nothing, Tuple{uIntermediateType, uIntermediateType, uIntermediateType, stageTimeType, stageTimeType}}
    polynomial_jac::FunctionWrapper{Nothing, Tuple{uIntermediateType, uIntermediateType, jacobianStackType, uIntermediateType, stageTimeType, stageTimeType}}
    polynomial_check::FunctionWrapper{Nothing, Tuple{uIntermediateType, uIntermediateType, jacobianStackType, uIntermediateType, stageTimeType, stageTimeType}}
    stage_values::FunctionWrapper{Nothing, Tuple{stageType, uIntermediateType, stageType, stageTimeType, stageTimeType}}
    stage_jac::FunctionWrapper{Nothing, Tuple{stageType, Array{JT, 3}, uIntermediateType, stageType, stageTimeType, stageTimeType}}
    wrapped_f::RHS
    kernel_parameters::Parameters
    history_start::Int                 # accepted-step count at the last history reset
    u::uType
    uprev::uType
    uprev2::uType
    # State and time two steps back (extrapolation, third divided differences).
    uprev3::uType
    uhist::uType           # uprev2 of the previous step, becomes uprev3 at the next
    tprev2::tType
    t_hist::tType
    J::jacobianType        # Newton matrix M (holds its factorization after the solve)
    Jk::jacobianStackType  # ∂c_k/∂u, k = 1:Q, in the storage layout of Mtmp
    Mkept::jacobianType             # matrix whose factorization J holds
    Mtmp::jacobianType              # assembly scratch; holds endpoint f' after validation
    Jcheck::jacobianStackType       # singleton third-dimension view of Mtmp
    Mrow_norm::rowBufferType
    JWrow_norm::rowBufferType
    row_change::rowBufferType
    utilde::uIntermediateType        # Newton increment z (stage value - uprev)
    uintermediate::uIntermediateType # uprev + z
    rhs::uIntermediateType           # A_inc(uprev): explicit right-hand side
    rhs_embedded::uIntermediateType  # A1_inc(uprev): embedded right-hand side
    predictor::uIntermediateType     # B_inc(uprev): for the polynomial predictor
    tmp::uIntermediateType           # B_inc at the iterate, then the residual
    tmp_embedded::uIntermediateType  # B1_inc at the iterate / highest Taylor term
    stage_error::uIntermediateType   # filtered main residual for convergence validation
    atmp::uNoUnitsType
    fsalfirst::rateType
    fsallast::rateType
    linsolve::F1
    # One factor W of the error filter, its scaled Jacobian JW, and its solver.
    # For degree one the solver and matrix alias those of the Newton solve.
    W::jacobianType
    JW::jacobianType
    linsolve_filter::F2
    filter_valid::Bool
    embedded_filtered::Bool
    # Solvers probed at initialization may return a separate solution buffer.
    detached_solution::Bool
    detached_filter::Bool
    direct_lu::Bool            # Newton matrix and filter: dense_lu!/dense_solve! in place
    pivJ::Vector{Int}
    pivW::Vector{Int}
    bandJ::Union{Nothing, TaylorBandLU{JT}}
    bandW::Union{Nothing, TaylorBandLU{JT}}
    κ::Tol
    ηold::Tol
    ηleak::Tol         # last measured stiff rate of the leak test (leak_stop_rate) ...
    ηleak_h::tType     # ... and the step size it was measured at
    status::NLStatus
    iter::Int          # total corrections in this stage solve, including a restart
    ncoefjac::Int      # full coefficient-Jacobian evaluations
    ncheckjac::Int     # endpoint validation Jacobian evaluations (including degree 1)
    nendpoint_refresh::Int
    nrestart::Int
    nvalidation_fail::Int
    nfilter_recovery::Int # bounded filtered-direction recovery attempts
    nleak::Int         # stage candidates rejected by the leak test (derivative stages)
    reduced_check_h::stageTimeType # last distance where only the lifted check passed
    jac_valid::Bool             # whether Jk has been formed
    constant_jacobian::Bool     # symbolic proof that every Jk is independent of (u, t)
    lu_valid::Bool              # whether J holds a factorization (of Mkept)
    newton_failed::Bool # a Newton iteration failed since the last accepted step
    newton_limit::Bool  # slow convergence or recovery: do not grow dt
    newton_rate_measured::Bool # whether the final attempt measured a contraction rate
    newton_slow::Bool   # measured slow convergence, independent of recovery
    recovery_since_accept::Bool # nonlinear recovery; retained through error retries until acceptance
    dt_cap::tType       # |dt| above which the Newton iteration last failed (0: none)
    # Fast steps required at the step-size cap before lifting it and probing again.
    cap_probe::Int
    cap_streak::Int
    cap_raised::Bool
    factored::FN        # FactoredNewton (newton_matrix = :auto or :factored), otherwise nothing
    # V and Fst are n×Q, and Jst holds the single n×n endpoint Jacobian.
    stage_system::Bool
    # Automatic switching probes the reduced form after fast derivative-stage steps.
    stage_auto::Bool
    use_stages::Bool
    stage_trial::Bool
    stage_probe::Int
    stage_streak::Int
    stage_recovery::Bool
    stage_handover::Bool # a same-step rescue; retained through error retries until acceptance
    V::stageType
    V0::stageType
    stages_h::stageTimeType
    stages_valid::Bool
    Fst::stageType
    Jst::Array{JT, 3}
    stage_factors::SF              # factors (I + λ_i hJ) of the simplified Newton matrix
    rb::stageVecType               # right-hand side (Qn) and solution dv of the stage system
    dv::stageVecType
    r0::uIntermediateType
    dz::uIntermediateType
    # Start-of-step Jacobian and scratch space for stage_leak_norm!.
    Jprev::Array{JT, 3}
    jprev_valid::Bool
    endpoint_jac_u::uIntermediateType
    endpoint_jac_t::tType
    endpoint_jac_valid::Bool
    fsallast_ready::Bool
    stage_initialized::Bool
    leak_p::uIntermediateType
    leak_q::uIntermediateType
    leak_w::uIntermediateType
    stage_jac_valid::Bool
    constant_stage_jacobian::Bool
    lu_stages_valid::Bool
end

function alg_cache(
        alg::ImplicitTaylor{P, Q}, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits},
        ::Type{tTypeNoUnits}, uprev, uprev2, f, t, dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {P, Q, uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    return implicit_taylor_cache(
        alg, u, rate_prototype, uEltypeNoUnits,
        uBottomEltypeNoUnits, uprev, uprev2, f, t, p
    )
end

function implicit_taylor_polynomials(alg::ImplicitTaylor{P, Q}, polynomial_f, p, n, accept_band) where {P, Q}
    band = nothing
    if is_taylor_pade(alg)
        # Increment form: z + B_inc(uprev + z, t + h, h) = A_inc(uprev, t, h).
        tuple_A, tuple_B = pade_increment_coefficients(Val(P), Val(Q))
        if uses_embedded(alg) || uses_divided3(alg)
            # Order-two methods use this until divided differences have enough states.
            P1, Q1 = embedded_degrees(P, Q)
            tuple_A1, tuple_B1 = pade_increment_coefficients(Val(P1), Val(Q1))
        else
            # Backward Euler: no embedded formula; the second outputs are unused.
            tuple_A1, tuple_B1 = tuple_A, tuple_B
        end
        implicit_specs = (
            (coefficient_sets = (tuple_B, tuple_B1), coefficient_jacobians = 0),
            (coefficient_sets = (tuple_B, tuple_B1), coefficient_jacobians = Q),
            (coefficient_sets = (tuple_B, tuple_B1), coefficient_jacobians = 1),
        )
        if P == 0
            polynomial_prev = nothing
            bundles, band = build_polynomial_bundles(polynomial_f, Val(true), p, implicit_specs, n, accept_band)
            polynomial_iter, polynomial_jac, polynomial_check = bundles
        else
            polynomial_start = alg.extrapolant === :polynomial && P + Q > 2
            previous_sets = polynomial_start ? (tuple_A, tuple_A1, tuple_B) : (tuple_A, tuple_A1)
            bundles, band = build_polynomial_bundles(
                polynomial_f, Val(true), p,
                ((coefficient_sets = previous_sets, coefficient_jacobians = 0), implicit_specs...), n, accept_band
            )
            previous, polynomial_iter, polynomial_jac, polynomial_check = bundles
            # Only the polynomial predictor needs B_inc(uprev).
            polynomial_prev = polynomial_start ? previous :
                (a, a1, b0, u, t, h) -> previous(a, a1, u, t, h)
        end
    else
        # μ-Taylor: z + T_inc(uprev + z, t + μh, -μh) = 0, then
        # u = u_c + T_inc(u_c, t_c, (1 - μ)h); c_P h^P gives the error estimate.
        tuple_T = taylor_increment_coefficients(Val(P))
        tuple_L = taylor_last_coefficients(Val(P))
        polynomial_prev = nothing
        polynomial_iter, polynomial_jac, polynomial_check =
            build_polynomial_bundles(
            polynomial_f, Val(true), p, (
                (coefficient_sets = (tuple_T, tuple_L), coefficient_jacobians = 0),
                (coefficient_sets = (tuple_T, tuple_L), coefficient_jacobians = P),
                (coefficient_sets = (tuple_T, tuple_L), coefficient_jacobians = 1),
            ), n
        )
    end
    if polynomial_prev === nothing
        polynomial_prev = (a, a1, b0, u, t, h) -> nothing
    end
    return polynomial_prev, polynomial_iter, polynomial_jac, polynomial_check, band
end

# Retrace on initialization and reported discontinuities when p cannot be copied safely.
struct UncachedTaylorParameters end

function implicit_taylor_parameter_snapshot(p)
    cacheable_taylor_parameters(p) || return UncachedTaylorParameters()
    return taylor_parameter_snapshot(p)
end

# Keep the correction separate from the residual in tmp.
struct DirectLUWorkspace{U}
    u::U
end

# Defer LinearSolve until a failed pivot or a change in bandwidth requires it.
mutable struct BandSolveWorkspace{U}
    u::U
    b::U
    fallback::Union{Nothing, LinearSolve.LinearCache}
end
BandSolveWorkspace(b) = BandSolveWorkspace(similar(b), b, nothing)

@noinline function checked_dolinsolve(integrator, work::BandSolveWorkspace; A = nothing, b, linu)
    if A === nothing
        return checked_dolinsolve(integrator, work.fallback; b, linu)
    end
    dense = A.upper < 0 ? A.data : Matrix(A)
    if work.fallback === nothing
        alg = if work.b isa AbstractMatrix
            LinearSolve.defaultalg(dense, similar(b, size(b, 1)), LinearSolve.OperatorAssumptions(true))
        end
        work.fallback = taylor_linear_workspace(
            dense, work.b, alg, integrator.u, integrator.p, integrator.t
        )
    end
    return checked_dolinsolve(integrator, work.fallback; A = dense, b, linu)
end

function taylor_band_matrices(T, n, degree, band)
    J = TaylorBandMatrix(T, n, band; factor = true)
    W = TaylorBandMatrix(T, n, band; factor = true)
    Mkept = TaylorBandMatrix(T, n, band)
    Mtmp = TaylorBandMatrix(T, n, band)
    JW = TaylorBandMatrix(T, n, band)
    Jcheck = reshape(Mtmp.data, size(Mtmp.data)..., 1)
    Jk = zeros(T, size(Mtmp.data)..., degree)
    return J, W, Mkept, Mtmp, JW, Jcheck, Jk
end

function taylor_linear_workspace(A, b, alg, linear_u, p, t)
    prob = LinearProblem(A, b, (nothing, linear_u, p, t); u0 = copy(b))
    return init(
        prob, alg, alias = LinearAliasSpecifier(alias_A = true, alias_b = true),
        assumptions = LinearSolve.OperatorAssumptions(true)
    )
end

function implicit_taylor_cache(
        alg::ImplicitTaylor{P, Q}, u, rate_prototype,
        ::Type{uEltypeNoUnits}, ::Type{uBottomEltypeNoUnits}, uprev, uprev2, f, t, p;
        linear_u = u
    ) where {P, Q, uEltypeNoUnits, uBottomEltypeNoUnits}
    # Store the original wrapper in the cache. Unwrap for tracing only, so
    # different right-hand sides can use the same AutoSpecialize cache type.
    polynomial_f = SciMLBase.unwrapped_f(f)
    parameters = implicit_taylor_parameter_snapshot(p)
    n = length(u)
    # Only the default, real assembled solver owns the matrix layout.
    accept_band = if !prepared_direct(alg) && n > 32 && Q >= 2 && alg.linsolve === nothing &&
            alg.newton_matrix === :assembled && u isa Array{<:Union{Float32, Float64}} &&
            t isa Union{Float32, Float64}
        band_worthwhile
    end
    kernels = implicit_taylor_polynomials(alg, polynomial_f, p, n, accept_band)
    band = prepared_direct(alg) ? nothing : last(kernels)::Union{Nothing, Tuple{Int, Int}}
    return build_implicit_taylor_cache(
        alg, u, rate_prototype, uEltypeNoUnits, uBottomEltypeNoUnits, uprev, uprev2,
        f, t, p, linear_u, parameters, kernels, band
    )
end

# Specialize on storage layout, but keep the generated RHS behind FunctionWrapper.
function build_implicit_taylor_cache(
        alg::ImplicitTaylor{P, Q}, u, rate_prototype,
        ::Type{uEltypeNoUnits}, ::Type{uBottomEltypeNoUnits}, uprev, uprev2,
        f, t, p, linear_u, parameters, @nospecialize(kernels::Tuple), band
    ) where {P, Q, uEltypeNoUnits, uBottomEltypeNoUnits}
    polynomial_prev, polynomial_iter, polynomial_jac, polynomial_check = kernels
    n = length(u)
    degree = is_taylor_pade(alg) ? Q : P
    fsalfirst = zero(rate_prototype)
    fsallast = zero(rate_prototype)
    # Residual norms are real even when the internal expansion center is complex.
    atmp = similar(u, typeof(real(zero(uEltypeNoUnits))))
    recursivefill!(atmp, false)
    uToltype = constvalue(typeof(real(zero(uBottomEltypeNoUnits))))
    promoted_eltype = is_mu_taylor(alg) ? promote_type(eltype(u), typeof(alg.μ)) : eltype(u)
    stageTimeType = is_mu_taylor(alg) ? promote_type(typeof(t), typeof(alg.μ)) : typeof(t)
    tmp = similar(u, promoted_eltype)
    tmp_embedded = similar(tmp)
    stage_error = similar(tmp)
    rhs, rhs_embedded, predictor = similar(tmp), similar(tmp), similar(tmp)
    uintermediate = similar(tmp)
    utilde = similar(tmp)
    tmp_vec = _vec(tmp)
    κ = alg.κ !== nothing ? convert(uToltype, alg.κ) : convert(uToltype, 1 // 100)
    if band === nothing
        J = ArrayInterface.zeromatrix(tmp_vec)
        Mkept, Mtmp = ArrayInterface.zeromatrix(tmp_vec), ArrayInterface.zeromatrix(tmp_vec)
        Jcheck = reshape(Mtmp, n, n, 1)
        Jk = zeros(eltype(J), n, n, degree)
    else
        J, W, Mkept, Mtmp, JW, Jcheck, Jk = taylor_band_matrices(eltype(tmp), n, degree, band)
    end
    # Cache row norms for the column-major scans at n > 32.
    row_change = zeros(typeof(real(zero(eltype(J)))), n > 32 ? n : 0)
    Mrow_norm = n > 32 ? similar(row_change) : row_change
    JWrow_norm = n > 32 ? similar(row_change) : row_change
    # Small dense assembled solves use the in-place LU kernels by default.
    factored = factored_newton(alg, J)
    direct_lu = prepared_direct(alg) || (
        alg.linsolve === nothing && J isa Matrix && n <= DIRECT_LU_MAX &&
            alg.newton_matrix === :assembled
    )
    linsolve = if direct_lu
        DirectLUWorkspace(similar(tmp_vec))
    elseif band !== nothing
        BandSolveWorkspace(similar(tmp_vec))
    else
        taylor_linear_workspace(J, tmp_vec, alg.linsolve, linear_u, p, t)
    end
    if degree > 1
        if band === nothing
            W = ArrayInterface.zeromatrix(tmp_vec)
            JW = ArrayInterface.zeromatrix(tmp_vec)
        end
        # Default solvers filter the main and embedded defects as two columns.
        filter_rhs = alg.linsolve === nothing && uses_embedded(alg) ?
            zeros(eltype(tmp), length(tmp), 2) : copy(tmp_vec)
        filter_alg = alg.linsolve
        if band === nothing && !direct_lu && filter_alg === nothing
            # Choose by the state dimension, as for a vector right-hand side.
            filter_alg = LinearSolve.defaultalg(W, tmp_vec, LinearSolve.OperatorAssumptions(true))
            # Small filters: generic LU avoids the call overhead of Accelerate.
            if 10 < n <= 24 && eltype(W) <: Union{Float32, Float64} &&
                    filter_alg.alg === LinearSolve.DefaultAlgorithmChoice.AppleAccelerateLUFactorization
                filter_alg = LinearSolve.DefaultLinearSolver(LinearSolve.DefaultAlgorithmChoice.GenericLUFactorization)
            end
        end
        linsolve_filter = if direct_lu
            DirectLUWorkspace(filter_rhs)
        elseif band !== nothing
            BandSolveWorkspace(filter_rhs)
        else
            taylor_linear_workspace(W, filter_rhs, filter_alg, linear_u, p, t)
        end
    else
        W, JW, linsolve_filter = J, J, linsolve
    end
    try_band = alg.linsolve === nothing && alg.newton_matrix === :assembled &&
        !direct_lu && degree > 1 && (band !== nothing || J isa Matrix{<:Union{Float32, Float64}})
    bandJ = try_band ? TaylorBandLU(J) : nothing
    bandW = try_band ? TaylorBandLU(W) : nothing
    # A band solve checks for a detached buffer only on fallback.
    probe = !direct_lu && !try_band
    detached_solution = probe && solution_detached(linsolve, J)
    detached_filter = degree > 1 ? probe && solution_detached(linsolve_filter, W) : detached_solution
    pivJ = zeros(Int, direct_lu ? n : 0)
    pivW = zeros(Int, direct_lu && degree > 1 ? n : 0)

    # Pairing conjugate Padé roots requires real stage equations. The factored
    # Newton matrix option belongs to the increment form.
    if prepared_direct(alg)
        stage_system = prepared_mode(alg) !== :reduced
        defer_stages = prepared_mode(alg) === :auto
    else
        stage_system = is_taylor_pade(alg) && Q >= 2 && alg.stages in (:derivative, :auto) &&
            alg.newton_matrix === :assembled && J isa Union{Matrix, TaylorBandMatrix} && eltype(J) <: Real
        defer_stages = stage_system && alg.stages === :auto && alg.linsolve === nothing
    end
    uIntermediateType = typeof(tmp)
    if stage_system && !defer_stages
        _, tuple_B = pade_increment_coefficients(Val(P), Val(Q))
        stage_values, stage_jac = build_stage_bundles(
            SciMLBase.unwrapped_f(f), Val(true), p, Q, n;
            jacobian_order = 0
        )
        V, V0, Fst = zeros(eltype(tmp), n, Q), zeros(eltype(tmp), n, Q), zeros(eltype(tmp), n, Q)
        Jst = zeros(eltype(J), n, n, 1)
        stage_factors = build_stage_factors(tuple_B, J, alg.linsolve, linear_u, p, t; direct = direct_lu)
        rb, dv = zeros(eltype(tmp), Q * n), zeros(eltype(tmp), Q * n)
        r0, dz = similar(tmp), similar(tmp)
        Jprev = zeros(eltype(J), n, n, 1)
        endpoint_jac_u = similar(tmp)
        leak_p, leak_q, leak_w = similar(tmp), similar(tmp), similar(tmp)
        constant_stage_jacobian = stage_jac.constant_jacobian
        stage_initialized = true
    else
        stage_values = (F, u, V, t, h) -> nothing
        stage_jac = (F, J, u, V, t, h) -> nothing
        V, V0, Fst = zeros(eltype(tmp), 0, 0), zeros(eltype(tmp), 0, 0), zeros(eltype(tmp), 0, 0)
        Jst = zeros(eltype(J), 0, 0, 0)
        stage_factors = defer_stages ? deferred_stage_factors(J, direct_lu) : nothing
        rb, dv = zeros(eltype(tmp), 0), zeros(eltype(tmp), 0)
        r0, dz = tmp, tmp
        Jprev = Jst
        endpoint_jac_u = tmp
        leak_p, leak_q, leak_w = tmp, tmp, tmp
        constant_stage_jacobian = false
        stage_initialized = false
    end
    stageType, stageJacType = typeof(V), typeof(Jst)
    valuestype = FunctionWrapper{Nothing, Tuple{stageType, uIntermediateType, stageType, stageTimeType, stageTimeType}}
    stagejactype = FunctionWrapper{Nothing, Tuple{stageType, stageJacType, uIntermediateType, stageType, stageTimeType, stageTimeType}}

    ηold = one(uToltype)
    iter = 0
    status = Convergence
    jacobianStackType = typeof(Jk)
    prevtype = FunctionWrapper{Nothing, Tuple{uIntermediateType, uIntermediateType, uIntermediateType, uIntermediateType, stageTimeType, stageTimeType}}
    itertype = FunctionWrapper{Nothing, Tuple{uIntermediateType, uIntermediateType, uIntermediateType, stageTimeType, stageTimeType}}
    jactype = FunctionWrapper{Nothing, Tuple{uIntermediateType, uIntermediateType, jacobianStackType, uIntermediateType, stageTimeType, stageTimeType}}
    return ImplicitTaylorCache(
        alg.μ, t, prevtype(polynomial_prev), itertype(polynomial_iter), jactype(polynomial_jac), jactype(polynomial_check),
        valuestype(stage_values), stagejactype(stage_jac),
        f, parameters, 0,
        u, uprev, uprev2, zero(u), zero(u), t, t, J, Jk, Mkept, Mtmp, Jcheck,
        Mrow_norm, JWrow_norm, row_change, utilde, uintermediate, rhs, rhs_embedded, predictor,
        tmp, tmp_embedded, stage_error, atmp, fsalfirst, fsallast, linsolve, W, JW, linsolve_filter, false, false,
        detached_solution, detached_filter, direct_lu, pivJ, pivW, bandJ, bandW,
        κ, ηold, ηold, zero(t), status, iter, 0, 0, 0, 0, 0, 0, 0, zero(stageTimeType),
        false, polynomial_jac.constant_jacobian, false, false, false, false, false, false, zero(t), 1, 0, false, factored,
        stage_system, stage_system && alg.stages === :auto, stage_system && alg.stages === :derivative,
        false, 1, 0, false, false,
        V, V0, zero(stageTimeType), false, Fst, Jst, stage_factors,
        rb, dv, r0, dz, Jprev, false, endpoint_jac_u, t, false, false, stage_initialized,
        leak_p, leak_q, leak_w,
        false, constant_stage_jacobian, false
    )
end

@inline function update_implicit_taylor_kernels!(integrator, cache, initializing = false)
    p = integrator.p
    if cache.kernel_parameters isa UncachedTaylorParameters
        initializing || integrator.derivative_discontinuity || return false
    else
        same_taylor_parameters(cache.kernel_parameters, p) && return false
    end
    rebuild_implicit_taylor_kernels!(cache, unwrap_alg(integrator, true), p)
    return true
end

function update_stage_kernels!(cache, f, p, Q, n)
    values, jac = build_stage_bundles(f, Val(true), p, Q, n; jacobian_order = 0)
    cache.stage_values, cache.stage_jac = typeof(cache.stage_values)(values), typeof(cache.stage_jac)(jac)
    cache.constant_stage_jacobian = jac.constant_jacobian
    return nothing
end

@noinline function rebuild_implicit_taylor_kernels!(cache, alg::ImplicitTaylor{P, Q}, p) where {P, Q}
    parameters = implicit_taylor_parameter_snapshot(p)
    n = length(cache.u)
    polynomial_f = SciMLBase.unwrapped_f(cache.wrapped_f)
    packed = cache.J isa TaylorBandMatrix
    polynomial_prev, polynomial_iter, polynomial_jac, polynomial_check, band =
        implicit_taylor_polynomials(alg, polynomial_f, p, n, packed ? band_worthwhile : nothing)
    previous = typeof(cache.polynomial_prev)(polynomial_prev)
    iterate = typeof(cache.polynomial_iter)(polynomial_iter)
    jacobian = typeof(cache.polynomial_jac)(polynomial_jac)
    check = typeof(cache.polynomial_check)(polynomial_check)
    if cache.stage_initialized
        update_stage_kernels!(cache, polynomial_f, p, Q, n)
    end
    if packed
        # Retracing can change the width or remove the band altogether.
        cache.J, cache.W, cache.Mkept, cache.Mtmp, cache.JW, cache.Jcheck, cache.Jk =
            taylor_band_matrices(eltype(cache.J), n, Q, band)
        cache.linsolve.fallback = cache.linsolve_filter.fallback = nothing
    end
    cache.polynomial_prev = previous
    cache.polynomial_iter = iterate
    cache.polynomial_jac = jacobian
    cache.polynomial_check = check
    cache.constant_jacobian = polynomial_jac.constant_jacobian
    cache.kernel_parameters = parameters
    return nothing
end

struct TaylorLinearSolveFailure <: Exception
    message::String
end

Base.showerror(io::IO, err::TaylorLinearSolveFailure) = print(io, err.message)

@inline function check_finite_solution(u)
    all(isfinite, u) ||
        throw(TaylorLinearSolveFailure("ImplicitTaylor linear solve returned a nonfinite solution"))
    return u
end

@inline function check_linear_solution(result)
    SciMLBase.successful_retcode(result.retcode) ||
        throw(TaylorLinearSolveFailure("ImplicitTaylor linear solve failed: $(result.retcode)"))
    check_finite_solution(result.u)
    return result
end

@inline checked_dolinsolve(args...; kwargs...) = check_linear_solution(dolinsolve(args...; kwargs...))

@inline function store_linear_solution!(dest, result, detached, band)
    if band === nothing ? detached : result.u !== dest
        copyto!(dest, result.u)
    end
    return nothing
end

# Probe whether the linear solver writes into its supplied solution buffer.
function solution_detached(linsolve, A)
    fill!(A, zero(eltype(A)))
    @inbounds for i in 1:size(A, 1)
        A[i, i] = one(eltype(A))
    end
    LinearSolve.reinit!(linsolve; A)
    fill!(linsolve.b, one(eltype(linsolve.b)))
    result = check_linear_solution(LinearSolve.solve!(linsolve))
    return result.u !== linsolve.u
end

function get_fsalfirstlast(cache::ImplicitTaylorCache, u)
    return (cache.fsalfirst, cache.fsallast)
end

struct ImplicitTaylorConstantCache{C} <: OrdinaryDiffEqConstantCache
    stage_cache::C
end

# Out-of-place problems are solved through the in-place vector stage equations.
taylor_state(::Nothing, v) = only(v)
taylor_state(shape::Tuple, v) = reshape(v, shape)
taylor_result(u::Number, v) = only(v)
taylor_result(u::AbstractArray, v) = ArrayInterface.restructure(u, copy(v))

function alg_cache(
        alg::ImplicitTaylor, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2,
        f, t, dt, reltol, p, calck, ::Val{false}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    state = u isa Number ? [u] : collect(vec(u))
    rates = rate_prototype isa Number ? [rate_prototype] : collect(vec(rate_prototype))
    original_f = SciMLBase.unwrapped_f(f)
    shape = u isa Number ? nothing : size(u)
    f! = function (du, v, p, t)
        value = original_f(taylor_state(shape, v), p, t)
        if value isa Number
            du[1] = value
        else
            copyto!(du, vec(value))
        end
        return nothing
    end
    cache = implicit_taylor_cache(
        alg, state, rates, uEltypeNoUnits,
        uBottomEltypeNoUnits, copy(state), copy(state), SciMLBase.ODEFunction{true}(f!), t, p; linear_u = u
    )
    return ImplicitTaylorConstantCache(cache)
end

@inline function SciMLBase.get_tmp_cache(
        integrator, alg::Union{ImplicitTaylor},
        cache::OrdinaryDiffEqMutableCache
    )
    return (cache.tmp, cache.atmp)
end
