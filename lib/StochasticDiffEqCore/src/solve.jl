function _get_alias_noise_from_kwargs(; alias_noise = nothing, alias = nothing, kwargs...)
    if alias_noise !== nothing
        return alias_noise
    elseif alias !== nothing && hasproperty(alias, :alias_noise) && alias.alias_noise !== nothing
        return alias.alias_noise
    else
        return true
    end
end

function SciMLBase.__solve(
        prob::SciMLBase.AbstractRODEProblem,
        alg::Union{StochasticDiffEqAlgorithm, StochasticDiffEqRODEAlgorithm};
        kwargs...
    )
    integrator = SciMLBase.__init(prob, alg; kwargs...)
    solve!(integrator)
    if prob isa SciMLBase.AbstractRODEProblem &&
            typeof(prob.noise) == typeof(integrator.sol.W) &&
            _get_alias_noise_from_kwargs(; kwargs...)
        copy!(prob.noise, integrator.sol.W)
    end
    return integrator.sol
end

# More specific method for JumpProblem to win over JumpProcesses.jl's ambiguity fix dispatch
function SciMLBase.__solve(
        prob::JumpProblem,
        alg::Union{StochasticDiffEqAlgorithm, StochasticDiffEqRODEAlgorithm};
        merge_callbacks = true, kwargs...
    )
    kwargs = DiffEqBase.merge_problem_kwargs(prob; merge_callbacks, kwargs...)
    integrator = _sde_init(prob, alg; kwargs...)
    solve!(integrator)
    if concrete_prob(prob) isa SciMLBase.AbstractRODEProblem &&
            typeof(concrete_prob(prob).noise) == typeof(integrator.sol.W) &&
            _get_alias_noise_from_kwargs(; kwargs...)
        copy!(concrete_prob(prob).noise, integrator.sol.W)
    end
    return integrator.sol
end

"""
    concrete_prob(prob) -> prob

The underlying differential equation problem carried by `prob`.

For an `SDEProblem`, `RODEProblem`, or `DiscreteProblem` this is `prob` itself; for a
`JumpProblem` it is the wrapped `prob.prob`. Setup code that needs to inspect the
problem's `f`, `u0`, or `tspan` goes through this so it works uniformly with and
without a jump wrapper.
"""
concrete_prob(prob) = prob
concrete_prob(prob::JumpProblem) = prob.prob

"""
    _resolve_rng(rng, seed, prob) -> (rng, seed, rng_provided)

Resolve the RNG and seed for an SDE/RODE integration from the user-provided
`rng` and `seed` kwargs plus the problem's stored seed.
"""
function _resolve_rng(rng, seed, prob)
    if rng !== nothing
        if !(rng isa Random.AbstractRNG)
            throw(
                ArgumentError(
                    "`rng` must be an `AbstractRNG`, got $(typeof(rng))."
                )
            )
        end
        if rng isa Random.TaskLocalRNG
            # TaskLocalRNG is the ensemble-layer default, not an explicit
            # per-trajectory RNG. If the user set an explicit seed (via the
            # `seed` kwarg or `prob.seed`, typically from `remake(prob, seed=…)`
            # inside `prob_func`), respect it over the TaskLocalRNG so
            # `remake(prob, seed=s)` inside an ensemble is actually reproducible.
            if !iszero(seed)
                return Random.Xoshiro(seed), seed, false
            elseif prob isa SciMLBase.AbstractRODEProblem && !iszero(prob.seed)
                return Random.Xoshiro(prob.seed), prob.seed, false
            end
            _seed = rand(rng, UInt64)
            return Random.Xoshiro(_seed), _seed, true
        end
        return rng, UInt64(0), true
    end
    _seed = if iszero(seed)
        if (!(prob isa SciMLBase.AbstractRODEProblem) || iszero(prob.seed))
            seed_multiplier() * rand(UInt64)
        else
            prob.seed
        end
    else
        seed
    end
    return Random.Xoshiro(_seed), _seed, false
end

"""
    _z_prototype(alg, rand_prototype, iip::Bool) -> rand_prototype2

Compute the Z process prototype for algorithms that need an extra Brownian process.
Default: use rand_prototype itself as Z prototype (same shape as W).
Solver subpackages override this for algorithms with special Z requirements
(e.g., PL1WM, RKMilGeneral, W2Ito1).
"""
function _z_prototype(alg, rand_prototype, iip::Bool)
    return rand_prototype
end

"""
    _z_prototype(alg, rand_prototype, iip::Bool, dt) -> rand_prototype2

Step-size aware form of [`_z_prototype`](@ref), used when the size of the Z process
depends on the step size — as it does for Lévy area truncations, where the number of
retained series terms is chosen from the accuracy the step size demands.

`dt` is the initial step size as passed to `solve`, which is zero when the caller left
it to be determined automatically. Since the Z prototype must be built before the
initial step size is known, an algorithm that sizes from `dt` needs a fallback for
that case.

Defaults to the three-argument form, so an override only has to be added by
algorithms that actually need the step size.
"""
function _z_prototype(alg, rand_prototype, iip::Bool, dt)
    return _z_prototype(alg, rand_prototype, iip)
end

mutable struct WienerDrawCache{W, Z}
    primary::W
    auxiliary::Z
end

@inline function _scaled_wiener_prototype(draws, time)
    increment_zero = sqrt(oneunit(time)) * zero(eltype(draws))
    return fill!(similar(draws, typeof(increment_zero)), increment_zero)
end
@inline _scaled_wiener_prototype(::Nothing, time) = nothing

@inline _wiener_draws!(out, W, rng, T) = nothing

@inline function _wiener_draws!(out::Array, W, rng, T)
    cache = W.cache
    dims = size(out)
    if dims == size(W.dW) && T === eltype(cache.primary)
        if size(cache.primary) != dims
            cache.primary = similar(cache.primary, dims)
        end
        return Random.randn!(rng, cache.primary)
    elseif cache.auxiliary !== nothing && dims == size(W.dZ) && T === eltype(cache.auxiliary)
        if size(cache.auxiliary) != dims
            cache.auxiliary = similar(cache.auxiliary, dims)
        end
        return Random.randn!(rng, cache.auxiliary)
    end
    return nothing
end

@inline _wiener_draw(draws::Nothing, rng, T, i) = Base.randn(rng, T)
@inline _wiener_draw(draws::Array, rng, T, i) = @inbounds draws[i]

function _scaled_wiener_dist!(out, W, dt, u, p, t, rng)
    T = SciMLBase.unitfulvalue(eltype(out))
    draws = _wiener_draws!(out, W, rng, T)
    scale = @fastmath sqrt(abs(dt))
    # Scalar operations let the tape capture the sampled values by value.
    @inbounds for i in eachindex(out)
        out[i] = scale * _wiener_draw(draws, rng, T, i)
    end
    return out
end

function _scaled_wiener_bridge!(out, W, W0, Wh, q, h, u, p, t, rng)
    T = SciMLBase.unitfulvalue(eltype(out))
    draws = _wiener_draws!(out, W, rng, T)
    scale = @fastmath sqrt((1 - q) * q * abs(h))
    @inbounds for i in eachindex(out, Wh)
        out[i] = scale * _wiener_draw(draws, rng, T, i) + q * Wh[i]
    end
    return out
end

@static if isdefined(ArrayInterface, :untracked_zero)
    function _diagonal_rand_prototype(u::Array{T}, t, dt) where {T}
        if T <: Real && isconcretetype(T) && !(t isa Dual || dt isa Dual)
            primal_eltype = SciMLBase.unitfulvalue(T)
            primal_t = SciMLBase.unitfulvalue(t)
            primal_dt = SciMLBase.unitfulvalue(dt)
            tracked_time = typeof(primal_t) !== typeof(t) || typeof(primal_dt) !== typeof(dt)
            track_scale = tracked_time && primal_eltype <: AbstractFloat &&
                primal_t isa AbstractFloat && primal_dt isa AbstractFloat
            # ForwardDiff uses the scalar RNG stream for arrays of dual increments.
            if track_scale || (!tracked_time && !(T <: Dual) && primal_eltype !== T)
                state_zero = ArrayInterface.untracked_zero(T)
                if state_zero isa primal_eltype
                    increment_zero = state_zero / sqrt(oneunit(primal_t))
                    return fill!(similar(u, typeof(increment_zero)), increment_zero), track_scale
                end
            end
        end
        return (u .- u) ./ sqrt(oneunit(t)), false
    end
else
    @inline _different_broadcast(T, P) =
        Base.Broadcast.BroadcastStyle(T) !== Base.Broadcast.BroadcastStyle(P)

    function _diagonal_rand_prototype(u::Array, t, dt)
        primal_eltype = SciMLBase.unitfulvalue(eltype(u))
        primal_t = SciMLBase.unitfulvalue(t)
        primal_dt = SciMLBase.unitfulvalue(dt)
        track_scale = primal_eltype <: AbstractFloat &&
            primal_t isa AbstractFloat && primal_dt isa AbstractFloat && (
            _different_broadcast(typeof(t), typeof(primal_t)) ||
                _different_broadcast(typeof(dt), typeof(primal_dt))
        )
        if track_scale || (
                primal_t === t && primal_dt === dt && primal_eltype !== eltype(u) &&
                    _different_broadcast(typeof(u), Array{primal_eltype, ndims(u)})
            )
            increment_zero = zero(primal_eltype) / sqrt(oneunit(primal_t))
            return fill!(similar(u, typeof(increment_zero)), increment_zero), track_scale
        end
        return (u .- u) ./ sqrt(oneunit(t)), false
    end
end

# Separate methods (rather than one over the Union) so they are more specific than
# JumpProcesses' `__init(::JumpProblem, ::Union{StochasticDiffEqAlgorithm,
# StochasticDiffEqRODEAlgorithm})`, which merges `prob.kwargs` a second time after
# `init_call` has already merged them.
function SciMLBase.__init(_prob::JumpProblem, alg::StochasticDiffEqAlgorithm; kwargs...)
    return _sde_init(_prob, alg; kwargs...)
end

function SciMLBase.__init(_prob::JumpProblem, alg::StochasticDiffEqRODEAlgorithm; kwargs...)
    return _sde_init(_prob, alg; kwargs...)
end

function SciMLBase.__init(
        _prob::SciMLBase.AbstractRODEProblem,
        alg::Union{StochasticDiffEqAlgorithm, StochasticDiffEqRODEAlgorithm};
        kwargs...
    )
    return _sde_init(_prob, alg; kwargs...)
end

"""
    _sde_init(prob, alg; kwargs...) -> SDEIntegrator

Build the [`SDEIntegrator`](@ref) for `prob` and `alg`.

This is the body of `SciMLBase.__init` for SDE, RODE, and jump problems: it resolves
the options and the RNG, allocates the solution object, the algorithm cache
([`alg_cache`](@ref)) and the noise process, and returns the integrator positioned at
the initial condition. `solve` is `init` followed by `solve!`, so every documented
`solve` keyword is accepted here.

It is exposed separately from `__init` so that downstream packages which build on the
SDE integrator (for example StochasticDelayDiffEq) can construct one without going
through `SciMLBase.__init` dispatch.
"""
function _sde_init(
        _prob::Union{SciMLBase.AbstractRODEProblem, JumpProblem},
        alg::Union{StochasticDiffEqAlgorithm, StochasticDiffEqRODEAlgorithm};
        saveat = (),
        tstops = (),
        d_discontinuities = (),
        save_idxs = nothing,
        save_everystep = isempty(saveat),
        save_noise = save_everystep && (
            typeof(concrete_prob(_prob).f) <: Tuple ?
                SciMLBase.has_analytic(concrete_prob(_prob).f[1]) :
                SciMLBase.has_analytic(concrete_prob(_prob).f)
        ),
        save_on = true,
        save_start = save_everystep || isempty(saveat) || saveat isa Number ? true :
            concrete_prob(_prob).tspan[1] in saveat,
        save_end = nothing,
        callback = nothing,
        dense = false,
        calck = false,
        dt = eltype(concrete_prob(_prob).tspan)(0),
        adaptive = isadaptive(_prob, alg),
        gamma = isadaptive(alg) ? 9 // 10 : 0,
        abstol = nothing,
        reltol = nothing,
        qmin = qmin_default(alg),
        qmax = qmax_default(alg),
        qsteady_min = qsteady_min_default(alg),
        qsteady_max = qsteady_max_default(alg),
        beta2 = nothing,
        beta1 = nothing,
        qoldinit = isadaptive(alg) ? 1 // 10^4 : 0,
        controller = nothing,
        fullnormalize = true,
        failfactor = 2,
        delta = delta_default(alg),
        maxiters = adaptive ? 1000000 : typemax(Int),
        dtmax = eltype(concrete_prob(_prob).tspan)((concrete_prob(_prob).tspan[end] - concrete_prob(_prob).tspan[1])),
        dtmin = DiffEqBase.prob2dtmin(concrete_prob(_prob)),
        internalnorm = ODE_DEFAULT_NORM,
        isoutofdomain = ODE_DEFAULT_ISOUTOFDOMAIN,
        unstable_check = ODE_DEFAULT_UNSTABLE_CHECK,
        verbose = Standard(), force_dtmin = false,
        timeseries_errors = true, dense_errors = false,
        advance_to_tstop = false, stop_at_next_tstop = false,
        initialize_save = true,
        progress = false, progress_steps = 1000, progress_name = "SDE",
        progress_message = ODE_DEFAULT_PROG_MESSAGE,
        progress_id = :StochasticDiffEq,
        userdata = nothing,
        save_discretes = true,
        initialize_integrator = true,
        seed = UInt64(0),
        rng = nothing,
        alias = nothing,
        initializealg = DiffEqBase.DefaultInit(),
        kwargs...
    )
    # NOTE: JumpProblem kwargs merge is already done by init_call / __solve
    # before reaching _sde_init. DO NOT call merge_problem_kwargs again here.

    is_sde = _prob isa SDEProblem

    # ── Alias resolution (SDE/RODE-specific specifier types) ─────────────
    if alias isa Bool
        aliases = is_sde ? SciMLBase.SDEAliasSpecifier(; alias) :
            SciMLBase.RODEAliasSpecifier(; alias)
    elseif alias isa SciMLBase.SDEAliasSpecifier
        aliases = alias
    elseif alias isa SciMLBase.RODEAliasSpecifier
        aliases = alias
    else
        aliases = is_sde ? SciMLBase.SDEAliasSpecifier() :
            SciMLBase.RODEAliasSpecifier()
    end

    prob = concrete_prob(_prob)

    # ── RNG resolution ───────────────────────────────────────────────────
    _rng, _seed, _rng_provided = _resolve_rng(rng, seed, prob)

    # ── JumpProblem reset ────────────────────────────────────────────────
    if _prob isa JumpProblem
        alias_jumps = isnothing(aliases.alias_jumps) ? Threads.threadid() == 1 :
            aliases.alias_jumps === true
        _jump_seed = _rng_provided ? nothing : _seed
        if !alias_jumps
            _prob = JumpProcesses.resetted_jump_problem(_prob, _jump_seed)
        else
            JumpProcesses.reset_jump_problem!(_prob, _jump_seed)
        end
    end
    prob = concrete_prob(_prob)

    # ── SDE-specific validation ──────────────────────────────────────────
    if typeof(prob.f) <: Tuple
        if any(!OrdinaryDiffEqCore._is_identity_massmatrix, prob.f.mass_matrix)
            error("This solver is not able to use mass matrices.")
        end
    elseif prob isa SciMLBase.AbstractRODEProblem &&
            !OrdinaryDiffEqCore._is_identity_massmatrix(prob.f.mass_matrix) &&
            !alg_mass_matrix_compatible(alg)
        error("This solver is not able to use mass matrices.")
    end

    if prob isa SciMLBase.AbstractRODEProblem && typeof(prob.noise) <: NoiseProcess &&
            prob.noise.bridge === nothing && adaptive
        error("Bridge function must be given for adaptivity. Either declare this function in noise process or set adaptive=false")
    end

    if !alg_compatible(_prob, alg)
        error("The algorithm is not compatible with the chosen noise type. Please see the documentation on the solver methods")
    end

    if adaptive && !isadaptive(_prob, alg)
        error("The given solver is a Fixed timestep method and does not support adaptivity.")
    end

    # ── StochasticCompositeAlgorithm AutoSwitch → AutoSwitchCache ────────
    if alg isa StochasticCompositeAlgorithm && alg.choice_function isa AutoSwitch
        auto = alg.choice_function
        alg = StochasticCompositeAlgorithm(
            alg.algs,
            AutoSwitchCache(
                0, 0,
                auto.nonstiffalg,
                auto.stiffalg,
                auto.stiffalgfirst,
                auto.maxstiffstep,
                auto.maxnonstiffstep,
                auto.nonstifftol,
                auto.stifftol,
                auto.dtfac,
                auto.stiffalgfirst,
                auto.switch_max
            )
        )
    end

    # ── f/p/u aliasing (needed before cache construction) ────────────────
    alias_f = aliases.alias_f !== false
    alias_p = aliases.alias_p !== false
    alias_u0 = aliases.alias_u0 === true

    if alias_f
        f = prob.f
    else
        f = deepcopy(prob.f)
    end

    if alias_p
        p = prob.p
    else
        p = recursivecopy(prob.p)
    end

    if alias_u0
        u = prob.u0
    else
        u = recursivecopy(prob.u0)
    end

    if prob.u0 isa Tuple
        u = ArrayPartition(prob.u0, Val{true})
    end

    # ── Type computations (needed for cache) ─────────────────────────────
    tType = eltype(prob.tspan)
    uType = typeof(u)
    # A nothing state has no eltype; tolerances use scalar Float64.
    if u === nothing
        uBottomEltype = Float64
        uBottomEltypeNoUnits = Float64
        uEltypeNoUnits = Float64
    else
        uBottomEltype = recursive_bottom_eltype(u)
        uBottomEltypeNoUnits = recursive_unitless_bottom_eltype(u)
        uEltypeNoUnits = recursive_unitless_eltype(u)
    end
    tTypeNoUnits = typeof(one(tType))
    noise = prob isa SciMLBase.AbstractRODEProblem ? prob.noise : nothing
    tspan = prob.tspan
    t = tspan[1]

    # ── SDE-specific abstol/reltol defaults (1//10^2 vs ODE's 1//10^6) ──
    if abstol === nothing
        if uBottomEltypeNoUnits === uBottomEltype && !(uBottomEltype <: Integer)
            abstol = real(convert(uBottomEltype, oneunit(uBottomEltype) * 1 // 10^2))
        elseif uBottomEltype <: Integer
            abstol = real(oneunit(uBottomEltype) * 1 // 10^2)
        else
            abstol = 0
        end
    end

    if reltol === nothing
        if uBottomEltypeNoUnits === uBottomEltype && !(uBottomEltype <: Integer)
            reltol = real(convert(uBottomEltype, oneunit(uBottomEltype) * 1 // 10^2))
        elseif uBottomEltype <: Integer
            reltol = real(oneunit(uBottomEltype) * 1 // 10^2)
        else
            reltol = 0
        end
    end

    # Normalize user-supplied tolerances with `real.(...)`. Defaults above already
    # use `real(...)`; this covers complex abstol/reltol kwargs so
    # DiffEqBase.calculate_residuals does not StackOverflow.
    abstol = real.(abstol)
    reltol = real.(reltol)

    # ── rate_prototype / noise_rate_prototype (needed for cache) ─────────
    if isinplace(prob) && u isa AbstractArray && eltype(u) <: Number &&
            uBottomEltypeNoUnits == uBottomEltype
        if !(u isa ArrayPartition)
            rate_prototype = recursivecopy(u)
        else
            rate_prototype = similar(
                u, typeof.(
                    oneunit.(recursive_bottom_eltype.(u.x)) ./
                        oneunit(tType)
                )...
            )
        end
    else
        if uBottomEltypeNoUnits == uBottomEltype
            rate_prototype = u
        else
            rate_prototype = u / oneunit(tType)
        end
    end
    rateType = typeof(rate_prototype)

    if prob.f isa DynamicalSDEFunction
        noise_rate_prototype = rate_prototype.x[1]
    elseif is_diagonal_noise(prob)
        noise_rate_prototype = rate_prototype
    elseif prob isa SciMLBase.AbstractRODEProblem
        if prob isa SciMLBase.AbstractSDEProblem
            noise_rate_prototype = copy(prob.noise_rate_prototype)
        else
            noise_rate_prototype = copy(prob.rand_prototype)
        end
    else
        noise_rate_prototype = nothing
    end

    # ── uprev (needed for cache) ─────────────────────────────────────────
    uprev = recursivecopy(u)

    # ── rand_prototype (needed for noise creation) ───────────────────────
    track_wiener_scale = false
    if !(uType <: AbstractArray)
        rand_prototype = zero(u ./ u)
    else
        randElType = uBottomEltypeNoUnits
        if prob.f isa DynamicalSDEFunction
            rand_prototype = copy(noise_rate_prototype)
        elseif is_diagonal_noise(prob)
            if u isa SArray
                rand_prototype = zero(u)
            elseif prob isa SciMLBase.AbstractRODEProblem && noise === nothing &&
                    isinplace(prob) && u isa Array
                rand_prototype, track_wiener_scale = _diagonal_rand_prototype(u, t, dt)
            else
                rand_prototype = (u .- u) ./ sqrt(oneunit(t))
            end
        elseif prob isa SciMLBase.AbstractSDEProblem
            if issparse(u) || issparse(noise_rate_prototype)
                # Sparsity in g records which states a channel drives, not which
                # channels are idle: every column still draws an increment, so dW has
                # no structural zeros. A sparse dW also breaks caches that keep it and
                # an unconditionally dense dZ in one field type, and it sends randn!
                # through the generic AbstractArray loop, which consumes the RNG
                # differently from the Array method and so changes the path drawn
                # from a given seed.
                rand_prototype = adapt(
                    SciMLBase.parameterless_type(u), zeros(randElType, size(noise_rate_prototype, 2))
                )
            else
                rand_prototype = false .* noise_rate_prototype[1, :]
            end
        elseif prob isa SciMLBase.AbstractRODEProblem
            rand_prototype = copy(prob.rand_prototype)
        else
            rand_prototype = nothing
        end
    end

    # ── Callback merging for JumpProblem ─────────────────────────────────
    _callback = _prob isa JumpProblem ?
        CallbackSet(callback, _prob.jump_callback) : callback

    # ── Noise creation (WienerProcess / user noise handling) ─────────────
    if prob isa SciMLBase.AbstractRODEProblem && prob.noise === nothing
        rswm = isadaptive(alg) ? RSWM(adaptivealg = :RSwM3) : RSWM(adaptivealg = :RSwM1)
        if isinplace(prob)
            width = track_wiener_scale ? SciMLBase.unitfulvalue(dt) : dt
            rand_prototype2 = alg_needs_extra_process(alg) ? _z_prototype(alg, rand_prototype, true, width) : nothing
            if track_wiener_scale
                time = SciMLBase.unitfulvalue(t) === t ? dt : t
                draws = WienerDrawCache(rand_prototype, rand_prototype2)
                W = NoiseProcess{true}(
                    t, _scaled_wiener_prototype(rand_prototype, time),
                    _scaled_wiener_prototype(rand_prototype2, time),
                    _scaled_wiener_dist!, _scaled_wiener_bridge!;
                    save_everystep = save_noise, rng = _rng, cache = draws
                )
            else
                W = WienerProcess!(
                    t, rand_prototype, rand_prototype2,
                    save_everystep = save_noise,
                    rng = _rng
                )
            end
        else
            if alg_needs_extra_process(alg)
                rand_prototype2 = _z_prototype(alg, rand_prototype, false, dt)
                W = WienerProcess(
                    t, rand_prototype, rand_prototype2,
                    save_everystep = save_noise,
                    rng = _rng
                )
            else
                W = WienerProcess(
                    t, rand_prototype,
                    save_everystep = save_noise,
                    rng = _rng
                )
            end
        end
    elseif prob isa SciMLBase.AbstractRODEProblem
        _alias_noise = if hasproperty(aliases, :alias_noise) && aliases.alias_noise !== nothing
            aliases.alias_noise
        else
            true
        end
        W = _alias_noise ? copy(prob.noise) : prob.noise

        if alg_needs_extra_process(alg) && (!hasproperty(W, :dZ) || W.dZ === nothing)
            error("Higher order solver requires extra Brownian process Z. Thus `WienerProcess(t, W0)` is insufficient, you must use `WienerProcess(t, W0, Z0)` where `Z` is another Brownian process")
        end

        if W.reset
            if W isa Union{NoiseProcess, NoiseTransport} && W.reseed
                Random.seed!(W.rng, rand(_rng, UInt64))
            end
            if W.curt != t
                reinit!(W, t, t0 = t)
            end
        elseif W.curt != t
            error("Starting time in the noise process is not the starting time of the simulation. The noise process should be re-initialized for repeated use")
        end
    else
        @assert _prob isa JumpProblem
        W = nothing
    end

    # ── CompoundPoissonProcess for tau-leaping ───────────────────────────
    if _prob isa JumpProblem && _prob.regular_jump !== nothing
        if !isnothing(_prob.regular_jump.mark_dist) == nothing
            error("Mark distributions are currently not supported in SimpleTauLeaping")
        end

        jump_prototype = zeros(_prob.regular_jump.numjumps)
        c = _prob.regular_jump.c

        if isinplace(_prob.regular_jump)
            rate_constants = zeros(_prob.regular_jump.numjumps)
            _prob.regular_jump.rate(rate_constants, u ./ u, prob.p, tspan[1])
            P = CompoundPoissonProcess!(
                _prob.regular_jump.rate, t, jump_prototype,
                computerates = !alg_control_rate(alg) || !adaptive,
                save_everystep = save_noise,
                rng = _rng
            )
            alg_control_rate(alg) && adaptive &&
                P.cache.rate(P.cache.currate, u, p, tspan[1])
        else
            rate_constants = _prob.regular_jump.rate(u ./ u, prob.p, tspan[1])
            P = CompoundPoissonProcess(
                _prob.regular_jump.rate, t, jump_prototype,
                save_everystep = save_noise,
                computerates = !alg_control_rate(alg) || !adaptive,
                rng = _rng
            )
            alg_control_rate(alg) && adaptive &&
                (P.cache.currate = P.cache.rate(u, p, tspan[1]))
        end
    else
        jump_prototype = nothing
        c = nothing
        P = nothing
        rate_constants = nothing
    end

    # ── dW/dZ extraction, verbose conversion, alg_cache ──────────────────
    dW, dZ = isnothing(W) ? (nothing, nothing) : (W.dW, W.dZ)

    verbose_internal = if verbose isa Bool
        throw(
            ArgumentError(
                """
                Passing a `Bool` for `verbose` is no longer supported in OrdinaryDiffEq v7: `verbose` now takes a verbosity object.

                    solve(prob, alg; verbose = DEVerbosity(SciMLLogging.None()))  # was verbose = false
                    solve(prob, alg; verbose = DEVerbosity())                     # was verbose = true

                `DEVerbosity` and `SciMLLogging` are both exported by OrdinaryDiffEq, so no extra `using` is needed; from another solver package add `using DiffEqBase, SciMLLogging`. Per-message control is documented at https://docs.sciml.ai/OrdinaryDiffEq/stable/verbosity/
                """
            )
        )
    elseif verbose isa AbstractVerbosityPreset
        DEVerbosity(verbose)
    elseif verbose isa DEVerbosity
        verbose
    else
        throw(ArgumentError("verbose must be an AbstractVerbosityPreset or DEVerbosity"))
    end

    cache = alg_cache(
        alg, prob, u, dW, dZ, p, rate_prototype, noise_rate_prototype,
        jump_prototype, uEltypeNoUnits, uBottomEltypeNoUnits,
        tTypeNoUnits, uprev, f, t, dt, Val{isinplace(_prob)}, verbose_internal
    )

    # ── Delegate to public ODE `_ode_init` (concrete abstol/reltol already set) ─
    # Call public `_ode_init` after SDE defaults + `real.(...)`.
    # Pre-resolved Float64 kwargs keep a single kwcall layer so `@inferred solve`
    # stays concrete (OrdinaryDiffEq Core `__init` pre-resolves the same way).
    ode_alias = ODEAliasSpecifier(alias_u0 = true, alias_f = true, alias_p = true)

    tType = eltype(prob.tspan)

    integrator = OrdinaryDiffEqCore._ode_init(
        prob, alg;
        # Pre-built objects
        _cache = cache,
        _u = u,
        _uprev = uprev,
        W, P,
        sqdt = tType(dt),
        noise, c, rate_constants,
        seed = _seed,
        rng = _rng,
        controller,
        # SDE-specific defaults (passed through from SDE's kwargs)
        saveat, tstops, d_discontinuities,
        save_idxs, save_everystep, save_noise, save_on,
        save_start, save_end, callback = _callback,
        dense, calck, dt = iszero(dt) ? nothing : dt, adaptive,
        abstol, reltol,
        fullnormalize, failfactor,
        delta = convert.(uBottomEltypeNoUnits, delta),
        maxiters, dtmax, dtmin,
        internalnorm, isoutofdomain, unstable_check,
        verbose, force_dtmin,
        timeseries_errors, dense_errors,
        advance_to_tstop, stop_at_next_tstop,
        initialize_save, progress, progress_steps,
        progress_name, progress_message, progress_id,
        userdata, save_discretes, initialize_integrator,
        alias = ode_alias,
        initializealg,
        kwargs...
    )

    # ── Post-delegation: noise process next-step setup ───────────────────
    DiffEqNoiseProcess.setup_next_step!(integrator::SDEIntegrator)

    return integrator
end

# solve! is now provided by OrdinaryDiffEqCore (SciMLBase.solve!(::ODEIntegrator))
# handle_dt! and initialize_callbacks! are now provided by OrdinaryDiffEqCore
