hairer1999stiff = """@article{hairer1999stiff,
title={Stiff differential equations solved by Radau methods},
author={Hairer, Ernst and Wanner, Gerhard},
journal={Journal of Computational and Applied Mathematics},
volume={111},
number={1-2},
pages={93--111},
year={1999},
publisher={Elsevier}}"""

AdaptiveRadauPaper = """@article{AdaptiveRadauPaper,
author={Ekanathan, Shreyas and Smith, Oscar and Rackauckas, Christopher},
booktitle={2025 IEEE High Performance Extreme Computing Conference (HPEC)},
title={A Fully Adaptive Radau Method for the Efficient Solution of Stiff Ordinary Differential Equations at Low Tolerances},
year={2025},
pages={1-9},
doi={10.1109/HPEC67600.2025.11196706}}"""

extra_keyword_description = """
- `extrapolant`: TBD
- `smooth_est`: when `true`, the embedded error estimate is `(J - γ/dt M)⁻¹ (f₀ + M Σ eᵢzᵢ/dt)`, filtered
  as in Hairer's RADAU5. When `false` and the mass matrix is `I`, the linear solve is skipped and
  `-(dt/γ) (f₀ + Σ eᵢzᵢ/dt)`, its limit for small `dt J`, is used instead. With any other mass matrix that
  limit needs `M⁻¹`, so the filtered estimate is always used.
- `step_limiter!`: function of the form `limiter!(u, integrator, p, t)`"""
extra_keyword_default = """
extrapolant = :dense,
smooth_est = true,
step_limiter! = trivial_limiter!"""
radau3_extra_keyword_description = """
- `extrapolant`: TBD
- `step_limiter!`: function of the form `limiter!(u, integrator, p, t)`"""
radau3_extra_keyword_default = """
extrapolant = :dense,
step_limiter! = trivial_limiter!"""

@doc differentiation_rk_docstring(
    "An A-B-L stable fully implicit Runge-Kutta method with internal tableau complex basis transform for efficiency.
Similar to Hairer's SEULEX.",
    "RadauIIA3",
    "Fully-Implicit Runge-Kutta Method.";
    references = hairer1999stiff,
    extra_keyword_description = radau3_extra_keyword_description,
    extra_keyword_default = radau3_extra_keyword_default
)
struct RadauIIA3{AD, F, Tol, C1, C2, StepLimiter, CJ} <:
    OrdinaryDiffEqNewtonAdaptiveAlgorithm
    linsolve::F
    extrapolant::Symbol
    κ::Tol
    maxiters::Int
    fast_convergence_cutoff::C1
    new_W_γdt_cutoff::C2
    step_limiter!::StepLimiter
    autodiff::AD
    concrete_jac::CJ
end

function RadauIIA3(;
        autodiff = AutoForwardDiff(),
        concrete_jac = nothing,
        linsolve = nothing,
        extrapolant = :dense, fast_convergence_cutoff = 1 // 5,
        new_W_γdt_cutoff = 1 // 5,
        κ = nothing, maxiters = 10,
        step_limiter! = trivial_limiter!
    )
    autodiff = _fixup_ad(autodiff)

    return RadauIIA3(
        linsolve,
        extrapolant,
        κ,
        maxiters,
        fast_convergence_cutoff,
        new_W_γdt_cutoff,
        step_limiter!,
        autodiff,
        _unwrap_val(concrete_jac)

    )
end

@doc differentiation_rk_docstring(
    "An A-B-L stable fully implicit Runge-Kutta method with internal tableau complex basis transform for efficiency. 5th order method with excellent numerical stability. Good for highly stiff systems, problems requiring high-order implicit integration, systems with complex eigenvalue structures. Best for low tolerance stiff problems (<1e-9).",
    "RadauIIA5",
    "Fully-Implicit Runge-Kutta Method.";
    references = hairer1999stiff,
    extra_keyword_description,
    extra_keyword_default
)
struct RadauIIA5{AD, F, Tol, C1, C2, StepLimiter, CJ} <:
    OrdinaryDiffEqNewtonAdaptiveAlgorithm
    linsolve::F
    smooth_est::Bool
    extrapolant::Symbol
    κ::Tol
    maxiters::Int
    fast_convergence_cutoff::C1
    new_W_γdt_cutoff::C2
    step_limiter!::StepLimiter
    autodiff::AD
    concrete_jac::CJ
end

function RadauIIA5(;
        autodiff = AutoForwardDiff(),
        concrete_jac = nothing,
        linsolve = nothing,
        extrapolant = :dense, fast_convergence_cutoff = 1 // 5,
        new_W_γdt_cutoff = 1 // 5,
        κ = nothing, maxiters = 10, smooth_est = true,
        step_limiter! = trivial_limiter!
    )
    autodiff = _fixup_ad(autodiff)

    return RadauIIA5(
        linsolve,
        smooth_est,
        extrapolant,
        κ,
        maxiters,
        fast_convergence_cutoff,
        new_W_γdt_cutoff,
        step_limiter!,
        autodiff,
        _unwrap_val(concrete_jac)

    )
end

@doc differentiation_rk_docstring(
    "An A-B-L stable fully implicit Runge-Kutta method with internal tableau complex basis transform for efficiency.
Similar to Hairer's SEULEX.",
    "RadauIIA9",
    "Fully-Implicit Runge-Kutta Method.";
    references = hairer1999stiff,
    extra_keyword_description,
    extra_keyword_default
)
struct RadauIIA9{AD, F, Tol, C1, C2, StepLimiter, CJ} <:
    OrdinaryDiffEqNewtonAdaptiveAlgorithm
    linsolve::F
    smooth_est::Bool
    extrapolant::Symbol
    κ::Tol
    maxiters::Int
    fast_convergence_cutoff::C1
    new_W_γdt_cutoff::C2
    step_limiter!::StepLimiter
    autodiff::AD
    concrete_jac::CJ
end

function RadauIIA9(;
        autodiff = AutoForwardDiff(),
        concrete_jac = nothing,
        linsolve = nothing,
        extrapolant = :dense, fast_convergence_cutoff = 1 // 5,
        new_W_γdt_cutoff = 1 // 5,
        κ = nothing, maxiters = 10, smooth_est = true,
        step_limiter! = trivial_limiter!
    )
    autodiff = _fixup_ad(autodiff)

    return RadauIIA9(
        linsolve,
        smooth_est,
        extrapolant,
        κ,
        maxiters,
        fast_convergence_cutoff,
        new_W_γdt_cutoff,
        step_limiter!,
        autodiff,
        _unwrap_val(concrete_jac)

    )
end
@doc differentiation_rk_docstring(
    "An A-B-L stable fully implicit Runge-Kutta method with internal tableau complex basis transform for efficiency.
     Fully autonomous derivation of tableau for arbitrary order and order adaptivity.",
    "AdaptiveRadau",
    "Fully-Implicit Runge-Kutta Method.";
    references = AdaptiveRadauPaper,
    extra_keyword_description,
    extra_keyword_default
)
struct AdaptiveRadau{AD, F, Tol, C1, C2, StepLimiter, TO, CJ} <:
    OrdinaryDiffEqNewtonAdaptiveAlgorithm
    linsolve::F
    smooth_est::Bool
    extrapolant::Symbol
    κ::Tol
    maxiters::Int
    fast_convergence_cutoff::C1
    new_W_γdt_cutoff::C2
    step_limiter!::StepLimiter
    min_order::Int
    max_order::Int
    threading::TO
    autodiff::AD
    concrete_jac::CJ
end

function AdaptiveRadau(;
        autodiff = AutoForwardDiff(),
        concrete_jac = nothing,
        min_order = 5, max_order = 13, threading = false,
        linsolve = nothing,
        extrapolant = :dense, fast_convergence_cutoff = 1 // 5,
        new_W_γdt_cutoff = 1 // 5,
        κ = nothing, maxiters = 10, smooth_est = true,
        step_limiter! = trivial_limiter!
    )
    autodiff = _fixup_ad(autodiff)

    return AdaptiveRadau(
        linsolve,
        smooth_est,
        extrapolant,
        κ,
        maxiters,
        fast_convergence_cutoff,
        new_W_γdt_cutoff,
        step_limiter!, min_order, max_order, threading,
        autodiff,
        _unwrap_val(concrete_jac)

    )
end


gauss_legendre_docstring = """@article{butcher2008numerical,
title={Numerical Methods for Ordinary Differential Equations},
author={Butcher, John Charles},
year={2008},
publisher={Wiley}}"""

gauss_extra_keyword_description = """
- `extrapolant`: `:dense` uses the previous collocation polynomial as the Newton guess; `:constant` starts from zero
- `step_limiter!`: function of the form `limiter!(u, integrator, p, t)`"""
gauss_extra_keyword_default = """
extrapolant = :dense,
step_limiter! = trivial_limiter!"""

@doc differentiation_rk_docstring(
    "A symplectic fully implicit Runge-Kutta method based on Gauss-Legendre quadrature.
With s stages, the method has order 2s. Symplectic and A-stable, making it suitable
for Hamiltonian systems and problems requiring long-time geometric integration.

Adaptive stepping uses a same-node embedded method of order s-1
(err = dt * Σ (bᵢ - b̂ᵢ) f(Yᵢ), with bhat fixed by the s-1 moment
conditions and a zero s-th moment) and requires num_stages ≥ 2.",
    "GaussLegendre",
    "Fully-Implicit Runge-Kutta Method.";
    references = gauss_legendre_docstring,
    extra_keyword_description = gauss_extra_keyword_description,
    extra_keyword_default = gauss_extra_keyword_default
)
struct GaussLegendre{AD, F, P, Tol, C1, C2, StepLimiter, CJ} <:
    OrdinaryDiffEqNewtonAdaptiveAlgorithm
    linsolve::F
    precs::P
    extrapolant::Symbol
    κ::Tol
    maxiters::Int
    fast_convergence_cutoff::C1
    new_W_γdt_cutoff::C2
    controller::Symbol
    step_limiter!::StepLimiter
    num_stages::Int
    autodiff::AD
    concrete_jac::CJ
end

function GaussLegendre(;
        num_stages = 2,
        autodiff = AutoForwardDiff(),
        concrete_jac = nothing,
        linsolve = nothing, precs = nothing,
        extrapolant = :dense, fast_convergence_cutoff = 1 // 5,
        new_W_γdt_cutoff = 1 // 5,
        controller = :PI, κ = nothing, maxiters = 10,
        step_limiter! = trivial_limiter!
    )
    autodiff = _fixup_ad(autodiff)

    return GaussLegendre(
        linsolve,
        precs,
        extrapolant,
        κ,
        maxiters,
        fast_convergence_cutoff,
        new_W_γdt_cutoff,
        controller,
        step_limiter!,
        num_stages,
        autodiff,
        _unwrap_val(concrete_jac)
    )
end


if isdefined(SciMLBase, :alg_spec) && isdefined(SciMLBase, :ODEAlgSpec)
    SciMLBase.alg_spec(::Type{<:RadauIIA5}) = SciMLBase.ODEAlgSpec(
        id = :radauiia5,
        name = "RadauIIA5",
        families = (:firk,),
        domains = (:stiff,),
        coverage = :core,
        roles = (:recommended,),
        dense = true,
        autodiff = true,
        mass_matrix = true,
    )

    SciMLBase.alg_spec(::Type{<:RadauIIA3}) = SciMLBase.ODEAlgSpec(
        id = :radauiia3,
        name = "RadauIIA3",
        families = (:firk,),
        domains = (:stiff,),
        coverage = :comprehensive,
        dense = true,
        autodiff = true,
        mass_matrix = true,
    )

    SciMLBase.alg_spec(::Type{<:RadauIIA9}) = SciMLBase.ODEAlgSpec(
        id = :radauiia9,
        name = "RadauIIA9",
        families = (:firk,),
        domains = (:stiff,),
        coverage = :comprehensive,
        dense = true,
        autodiff = true,
        mass_matrix = true,
    )
end
