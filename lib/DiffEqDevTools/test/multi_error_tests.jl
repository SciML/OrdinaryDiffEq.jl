using OrdinaryDiffEq, DiffEqDevTools, Test
using OrdinaryDiffEqLowOrderRK: DP5, RK4
using ODEProblemLibrary: prob_ode_linear

prob = prob_ode_linear
abstols = 1 ./ 10 .^ (3:6)
reltols = 1 ./ 10 .^ (3:6)
setups = [Dict{Symbol, Any}(:alg => DP5())]

@testset "one error estimate (the default)" begin
    wp_set = WorkPrecisionSet(prob, abstols, reltols, setups; numruns = 2)
    @test available_errors(wp_set) == [:final]
    @test propertynames(wp_set[1].errors) == (:final,)
end

@testset "several error estimates from one run" begin
    wp_set = WorkPrecisionSet(
        prob, abstols, reltols, setups; numruns = 2,
        error_estimates = [:final, :l2, :L2]
    )
    @test available_errors(wp_set) == [:final, :l2, :L2]
    for e in available_errors(wp_set)
        @test all(isfinite, getproperty(wp_set[1].errors, e))
    end
end

@testset "positional constructors without the new fields" begin
    wp = WorkPrecision(prob, DP5(), abstols, reltols; name = "DP5", numruns = 2)
    bare = WorkPrecision(
        prob, abstols, reltols, wp.errors, wp.times, wp.dts, wp.stats, "DP5", :final,
        length(abstols)
    )
    @test isempty(bare.tags)

    wp_set = WorkPrecisionSet(
        [wp], 1, abstols, reltols, prob, setups, ["DP5"], :final, nothing
    )
    @test available_errors(wp_set) == [:final]
end

@testset "tolerances that fail keep the successful ones plottable" begin
    # Regression test: a failed solve records every error key while a successful one
    # records only the requested estimate, which StructArrays 0.7 rejects unless the
    # key sets are reconciled.
    wp = WorkPrecision(
        prob, RK4(), [1.0e-3, 1.0e-14], [1.0e-3, 1.0e-14];
        name = "RK4", numruns = 2, maxiters = 300
    )
    @test !isnan(wp.times[1])
    @test isnan(wp.times[2])
    @test isfinite(wp.errors.final[1])
    @test isnan(wp.errors.final[2])
end

@testset "direct WorkPrecision with error_estimates" begin
    wp_set = WorkPrecisionSet(
        prob, abstols, reltols, setups; numruns = 2,
        error_estimates = [:final, :l2, :L2]
    )
    wp_dir = WorkPrecision(
        prob, DP5(), abstols, reltols; name = "DP5", numruns = 2,
        error_estimates = [:final, :l2, :L2]
    )
    for e in (:final, :l2, :L2)
        @test all(isfinite, getproperty(wp_dir.errors, e))
        @test getproperty(wp_dir.errors, e) ≈ getproperty(wp_set[1].errors, e)
    end
    wp_nodense = WorkPrecision(
        prob, DP5(), abstols, reltols; name = "DP5", numruns = 2,
        dense = false, error_estimates = [:final, :l2, :L2]
    )
    @test all(isfinite, wp_nodense.errors.final)
    @test all(isfinite, wp_nodense.errors.l2)
    @test all(isnan, wp_nodense.errors.L2)
end

@testset "empty and all-empty error dicts" begin
    default_ks = (:L2, :L∞, :final, :l2, :l∞)

    sa_empty_typed = DiffEqDevTools._dicts_to_structarray(
        [Dict{Symbol, Float64}(), Dict{Symbol, Float64}()]
    )
    @test length(sa_empty_typed) == 2
    @test propertynames(sa_empty_typed) == default_ks
    for k in default_ks
        @test all(isnan, getproperty(sa_empty_typed, k))
    end

    sa_empty_untyped = DiffEqDevTools._dicts_to_structarray([Dict(), Dict()])
    @test length(sa_empty_untyped) == 2
    @test propertynames(sa_empty_untyped) == default_ks
    for k in default_ks
        @test all(isnan, getproperty(sa_empty_untyped, k))
    end

    sa_empty_int = DiffEqDevTools._dicts_to_structarray(
        [Dict{Symbol, Int}(), Dict{Symbol, Int}()], (:final,)
    )
    @test length(sa_empty_int) == 2
    @test propertynames(sa_empty_int) == (:final,)
    @test eltype(sa_empty_int.final) == Float64
    @test all(isnan, sa_empty_int.final)

    sa_custom = DiffEqDevTools._dicts_to_structarray(
        [Dict(), Dict(), Dict()], [:weak_final, :l2]
    )
    @test length(sa_custom) == 3
    @test propertynames(sa_custom) == (:l2, :weak_final)
    @test all(isnan, sa_custom.l2)
    @test all(isnan, sa_custom.weak_final)

    sa_empty_default = DiffEqDevTools._dicts_to_structarray([Dict(), Dict()], ())
    @test length(sa_empty_default) == 2
    @test propertynames(sa_empty_default) == default_ks

    sa_no_dicts = DiffEqDevTools._dicts_to_structarray(Dict{Symbol, Float64}[], (:final,))
    @test isempty(sa_no_dicts)
    @test propertynames(sa_no_dicts) == (:final,)
    @test eltype(sa_no_dicts.final) == Float64

    sa_no_dicts_default = DiffEqDevTools._dicts_to_structarray(Dict{Symbol, Float64}[])
    @test isempty(sa_no_dicts_default)
    @test propertynames(sa_no_dicts_default) == default_ks

    sa_mixed = DiffEqDevTools._dicts_to_structarray(
        [Dict{Symbol, Float64}(), Dict(:final => 0.5, :l2 => 0.25)], (:weak_final,)
    )
    @test length(sa_mixed) == 2
    @test propertynames(sa_mixed) == (:final, :l2)
    @test isnan(sa_mixed.final[1]) && sa_mixed.final[2] == 0.5
    @test isnan(sa_mixed.l2[1]) && sa_mixed.l2[2] == 0.25

    sa_nonempty_int = DiffEqDevTools._dicts_to_structarray(
        [Dict(:final => 1), Dict(:final => 2)]
    )
    @test propertynames(sa_nonempty_int) == (:final,)
    @test eltype(sa_nonempty_int.final) == Int
    @test sa_nonempty_int.final == [1, 2]

    wp = WorkPrecision(
        prob, [1.0e-3, 1.0e-4], [1.0e-3, 1.0e-4],
        DiffEqDevTools._dicts_to_structarray([Dict(), Dict()], (:final,)),
        [NaN, NaN], zeros(2), nothing, "failed", :final, 2
    )
    @test propertynames(wp.errors) == (:final,)
    @test all(isnan, wp.errors.final)
    @test wp_area(wp) == Inf
end
