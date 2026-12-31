function SciMLBenchmarkTools._sanitize_profile(profile::NonstiffODE)
    return NonstiffODE(;
        coverage = profile.coverage,
        accuracies = profile.accuracies,
        outputs = profile.outputs,
        external = profile.external,
        include_static = profile.include_static,
        include_simd = profile.include_simd,
        include_sdc = profile.include_sdc,
        include_tuning = profile.include_tuning,
        abstols = profile.abstols === nothing ? nothing : Float64.(profile.abstols),
        reltols = profile.reltols === nothing ? nothing : Float64.(profile.reltols),
        numruns = profile.numruns,
        maxiters = profile.maxiters,
        timeout = profile.timeout,
        reference_ids = profile.reference_ids,
        exclude = copy(profile.exclude),
        extra_setups = Dict{Symbol, Any}[_sanitize_setup(s) for s in profile.extra_setups],
    )
end

function _sanitize_ad_backends(ad_backends)
    ad_backends === nothing && return nothing
    if ad_backends isa AbstractVector || ad_backends isa Tuple
        return Tuple(b isa Symbol ? b : Symbol(string(b)) for b in ad_backends)
    end
    return Symbol(string(ad_backends))
end

function _sanitize_linsolves(linsolves)
    (linsolves === :auto || linsolves === :none || linsolves === nothing) && return linsolves
    return Tuple(
        x isa Pair ? (String(first(x)) => string(typeof(last(x)))) : string(typeof(x))
            for x in linsolves
    )
end

function _sanitize_preconditioners(preconditioners)
    (preconditioners === :auto || preconditioners === :none || preconditioners === nothing) && return preconditioners
    return Tuple(
        String(first(x)) => (;
            precs = nothing,
            concrete_jac = last(x) isa NamedTuple ? Bool(get(last(x), :concrete_jac, true)) : true,
            sundials_prec = nothing,
            sundials_psetup = nothing,
            sundials_prec_side = last(x) isa NamedTuple ? Int(get(last(x), :sundials_prec_side, 1)) : 1,
        )
            for x in preconditioners
    )
end

function SciMLBenchmarkTools._sanitize_profile(profile::StiffODE)
    return StiffODE(;
        coverage = profile.coverage,
        accuracies = profile.accuracies,
        outputs = profile.outputs,
        external = profile.external,
        include_static = profile.include_static,
        ad_backends = _sanitize_ad_backends(profile.ad_backends),
        abstols = profile.abstols === nothing ? nothing : Float64.(profile.abstols),
        reltols = profile.reltols === nothing ? nothing : Float64.(profile.reltols),
        numruns = profile.numruns,
        maxiters = profile.maxiters,
        timeout = profile.timeout,
        reference_ids = profile.reference_ids,
        exclude = copy(profile.exclude),
        extra_setups = Dict{Symbol, Any}[_sanitize_setup(s) for s in profile.extra_setups],
        linsolves = _sanitize_linsolves(profile.linsolves),
        preconditioners = _sanitize_preconditioners(profile.preconditioners),
        linsolve_anchor_ids = profile.linsolve_anchor_ids,
        large_threshold = profile.large_threshold,
    )
end

function SciMLBenchmarkTools._sanitize_profile(profile::NonstiffDDE)
    return NonstiffDDE(;
        coverage = profile.coverage,
        accuracies = profile.accuracies,
        outputs = profile.outputs,
        external = profile.external,
        include_static = profile.include_static,
        fpsolve = profile.fpsolve === nothing ? nothing : string(profile.fpsolve),
        abstols = profile.abstols === nothing ? nothing : Float64.(profile.abstols),
        reltols = profile.reltols === nothing ? nothing : Float64.(profile.reltols),
        numruns = profile.numruns,
        maxiters = profile.maxiters,
        timeout = profile.timeout,
        reference_ids = profile.reference_ids,
        exclude = copy(profile.exclude),
        extra_setups = Dict{Symbol, Any}[_sanitize_setup(s) for s in profile.extra_setups],
    )
end

function SciMLBenchmarkTools._sanitize_profile(profile::StiffDDE)
    return StiffDDE(;
        coverage = profile.coverage,
        accuracies = profile.accuracies,
        outputs = profile.outputs,
        external = profile.external,
        include_static = profile.include_static,
        include_explicit = profile.include_explicit,
        fpsolve = profile.fpsolve === nothing ? nothing : string(profile.fpsolve),
        abstols = profile.abstols === nothing ? nothing : Float64.(profile.abstols),
        reltols = profile.reltols === nothing ? nothing : Float64.(profile.reltols),
        numruns = profile.numruns,
        maxiters = profile.maxiters,
        timeout = profile.timeout,
        reference_ids = profile.reference_ids,
        exclude = copy(profile.exclude),
        extra_setups = Dict{Symbol, Any}[_sanitize_setup(s) for s in profile.extra_setups],
    )
end

function SciMLBenchmarkTools._sanitize_profile(profile::DAE)
    return DAE(;
        coverage = profile.coverage,
        accuracies = profile.accuracies,
        outputs = profile.outputs,
        external = profile.external,
        include_mass_matrix = profile.include_mass_matrix,
        include_dae_residual = profile.include_dae_residual,
        abstols = profile.abstols === nothing ? nothing : Float64.(profile.abstols),
        reltols = profile.reltols === nothing ? nothing : Float64.(profile.reltols),
        numruns = profile.numruns,
        maxiters = profile.maxiters,
        timeout = profile.timeout,
        reference_ids = profile.reference_ids,
        exclude = copy(profile.exclude),
        extra_setups = Dict{Symbol, Any}[_sanitize_setup(s) for s in profile.extra_setups],
        linsolves = _sanitize_linsolves(profile.linsolves),
        preconditioners = _sanitize_preconditioners(profile.preconditioners),
        linsolve_anchor_ids = profile.linsolve_anchor_ids,
        large_threshold = profile.large_threshold,
    )
end

function _sanitized_sde_kwargs(profile::Union{NonstiffSDE, StiffSDE})
    return (
        coverage = profile.coverage,
        accuracies = profile.accuracies,
        outputs = profile.outputs,
        external = profile.external,
        noise_type = profile.noise_type,
        error_mode = profile.error_mode,
        interpretation = profile.interpretation,
        include_fixed_step = profile.include_fixed_step,
        dts = profile.dts === nothing ? nothing : Float64.(profile.dts),
        test_dt = profile.test_dt,
        appxsol_setup = profile.appxsol_setup === nothing ? nothing : _sanitize_setup(profile.appxsol_setup),
        expected_value = _sanitize_meta_value(profile.expected_value),
        numruns_error = profile.numruns_error,
        trajectories = profile.trajectories,
        parallel_type = profile.parallel_type,
        abstols = profile.abstols === nothing ? nothing : Float64.(profile.abstols),
        reltols = profile.reltols === nothing ? nothing : Float64.(profile.reltols),
        numruns = profile.numruns,
        maxiters = profile.maxiters,
        timeout = profile.timeout,
        reference_ids = profile.reference_ids,
        exclude = copy(profile.exclude),
        extra_setups = Dict{Symbol, Any}[_sanitize_setup(s) for s in profile.extra_setups],
    )
end

SciMLBenchmarkTools._sanitize_profile(profile::NonstiffSDE) = NonstiffSDE(; _sanitized_sde_kwargs(profile)...)

function SciMLBenchmarkTools._sanitize_profile(profile::StiffSDE)
    return StiffSDE(; include_explicit = profile.include_explicit, _sanitized_sde_kwargs(profile)...)
end


# Preserve readability of format-1 saved reports written before `include_tuning::Bool` was
# inserted into `NonstiffODE` (between `include_sdc` and `abstols`).
function Serialization.deserialize(s::Serialization.AbstractSerializer, ::Type{NonstiffODE})
    coverage = Serialization.deserialize(s)
    accuracies = Serialization.deserialize(s)
    outputs = Serialization.deserialize(s)
    external = Serialization.deserialize(s)
    include_static = Serialization.deserialize(s)
    include_simd = Serialization.deserialize(s)
    include_sdc = Serialization.deserialize(s)
    next_val = Serialization.deserialize(s)
    if next_val isa Bool
        include_tuning = next_val
        abstols = Serialization.deserialize(s)
    else
        include_tuning = false
        abstols = next_val
    end
    reltols = Serialization.deserialize(s)
    numruns = Serialization.deserialize(s)
    maxiters = Serialization.deserialize(s)
    timeout = Serialization.deserialize(s)
    reference_ids = Serialization.deserialize(s)
    exclude = Serialization.deserialize(s)
    extra_setups = Serialization.deserialize(s)
    return NonstiffODE(
        coverage, accuracies, outputs, external,
        include_static, include_simd, include_sdc, include_tuning,
        abstols, reltols, numruns, maxiters, timeout,
        reference_ids, exclude, extra_setups,
    )
end
