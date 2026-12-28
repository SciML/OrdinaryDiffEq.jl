using SciMLTesting, OrdinaryDiffEqVerner, EnzymeCore, Test

run_qa(
    OrdinaryDiffEqVerner;
    reexports_allow = union(public_api_names(SciMLBase), (:SciMLBase,)),
    explicit_imports = true,
    ei_kwargs = (
        # `SciMLBase` module name is brought into scope by `@reexport using SciMLBase`
        # (intentional: this package re-exports the SciMLBase public API and also uses
        # it as a qualified accessor, e.g. `SciMLBase.solve`, `SciMLBase.AutoSpecialize`).
        no_implicit_imports = (; ignore = (:SciMLBase,)),
        # Qualified accesses to names that are not (yet) declared public by their owners.
        all_qualified_accesses_are_public = (;
            ignore = (
                # OrdinaryDiffEqCore — owner-internal, no public alternative
                :lorenz_pref, :lorenz_pref_params,
                # SciMLBase internals (not public on registered SciMLBase 3.30.x)
                :has_lazy_interpolation,
                # OrdinaryDiffEqCore test-only helpers (deliberately kept non-public)
                :lorenz, :lorenz_oop, :lorenz_p, :lorenz_p_params,
                # EnzymeCore rule registration hooks in OrdinaryDiffEqVernerEnzymeCoreExt
                :AugmentedReturn, :FwdConfigWidth, :RevConfigWidth,
                :augmented_primal, :forward, :inactive_type,
                :needs_primal, :needs_shadow, :reverse,
            ),
        ),
        # Explicit imports of names not (yet) declared public by their owners.
        all_explicit_imports_are_public = (;
            ignore = (
                # OrdinaryDiffEqCore — owner-internal, no public alternative
                :lorenz_pref, :lorenz_pref_params,
                # OrdinaryDiffEqCore owner-internal names (private codegen macros +
                # cache/interpolation internals deliberately not part of the public
                # solver-author API declared in PHASE A)
                Symbol("@fold"), Symbol("@OnDemandTableauExtract"),
                :CompiledFloats, :DerivativeOrderNotPossibleError,
                :_ode_interpolant!, :trivial_limiter!,
                # SciMLBase internals (not public on registered SciMLBase 3.30.x)
                Symbol("@def"), :_unwrap_val,
                # TruncatedStacktraces internal macro
                Symbol("@truncate_stacktrace"),
                # EnzymeCore and internal Verner helpers/tableaus in OrdinaryDiffEqVernerEnzymeCoreExt
                :Active, :Annotation, :BatchDuplicated, :BatchDuplicatedNoNeed,
                :BatchMixedDuplicated, :Const, :Duplicated, :DuplicatedNoNeed,
                :EnzymeRules, :MixedDuplicated, :make_zero,
                :RKV76IIaTableau,
                :Vern6ExtraStages, :Vern6InterpolationCoefficients, :Vern6Tableau,
                :Vern7ExtraStages, :Vern7InterpolationCoefficients, :Vern7Tableau,
                :Vern8ExtraStages, :Vern8InterpolationCoefficients, :Vern8Tableau,
                :Vern9ExtraStages, :Vern9InterpolationCoefficients, :Vern9Tableau,
                :_verner_add!, :_verner_axpy!, :_verner_dot, :_verner_lincomb,
                :_verner_lincomb!, :_verner_scale!, :_verner_scale_coeff,
                :_verner_scaled_lincomb, :_verner_scaled_lincomb!, :_verner_y0_axpy!,
            ),
        ),
    ),
)
