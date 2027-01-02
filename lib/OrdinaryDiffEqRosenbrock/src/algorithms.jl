# Rosenbrock Methods

# for Rosenbrock methods with step_limiter
for (Alg, desc, refs, is_W) in [
        (
            :Rosenbrock23,
            "An Order 2/3 L-Stable Rosenbrock-W method which is good for very stiff equations with oscillations at low tolerances. 2nd order stiff-aware interpolation.",
            "- Shampine L.F. and Reichelt M., (1997) The MATLAB ODE Suite, SIAM Journal of\n  Scientific Computing, 18 (1), pp. 1-22.",
            true,
        ),
        (
            :Rosenbrock32,
            "An Order 3/2 A-Stable Rosenbrock-W method which is good for mildly stiff equations without oscillations at low tolerances. Note that this method is prone to instability in the presence of oscillations, so use with caution. 2nd order stiff-aware interpolation.",
            "- Shampine L.F. and Reichelt M., (1997) The MATLAB ODE Suite, SIAM Journal of\n  Scientific Computing, 18 (1), pp. 1-22.",
            true,
        ),
        (
            :ROS3P,
            "3rd order A-stable and stiffly stable Rosenbrock method. Keeps high accuracy on discretizations of nonlinear parabolic PDEs.",
            "- Lang, J. & Verwer, ROS3P—An Accurate Third-Order Rosenbrock Solver Designed for\n  Parabolic Problems J. BIT Numerical Mathematics (2001) 41: 731. doi:10.1023/A:1021900219772",
            false,
        ),
        (
            :Rodas3,
            "3rd order A-stable and stiffly stable Rosenbrock method.",
            "- Sandu, Verwer, Van Loon, Carmichael, Potra, Dabdub, Seinfeld, Benchmarking stiff ode solvers for atmospheric chemistry problems-I. \n  implicit vs explicit, Atmospheric Environment, 31(19), 3151-3166, 1997.",
            false,
        ),
        (
            :Rodas3d,
            "3rd order L-stable stiffly accurate Rosenbrock method with a 2nd order embedded method,\nconstructed with damping parameter γ = 0.57281606 so that R(±∞) = 0 (damps both stable and\nunstable modes). Since this γ is a root of the 4th-order linear order condition, the method\nis 4th order on linear problems. Designed for steady-state focused DAE integration such as\nthe semi-implicit continuous Newton method, where fast damping toward the equilibrium\nmatters more than trajectory accuracy.",
            "- Yu, R., Gu, W., Xu, Y., Lu, S. (2024). Semi-implicit Continuous Newton Method\n  for Power Flow Analysis. arXiv:2312.02809. https://arxiv.org/abs/2312.02809",
            false,
        ),
        (
            :Rodas23W,
            "An Order 2/3 L-Stable Rosenbrock-W method for stiff ODEs and DAEs in mass matrix form. 2nd order stiff-aware interpolation and additional error test for interpolation.",
            "- Steinebach G., Rosenbrock methods within OrdinaryDiffEq.jl - Overview, recent developments and applications -\n  Preprint 2024. Proceedings of the JuliaCon Conferences.\n  https://proceedings.juliacon.org/papers/eb04326e1de8fa819a3595b376508a40",
            true,
        ),
        (
            :Rodas3P,
            "3rd order A-stable and stiffly stable Rosenbrock method with a stiff-aware 3rd order interpolant\nand additional error test for interpolation. Keeps accuracy on discretizations of linear parabolic PDEs.",
            "- Steinebach G., Rosenbrock methods within OrdinaryDiffEq.jl - Overview, recent developments and applications -\n  Preprint 2024. Proceedings of the JuliaCon Conferences.\n  https://proceedings.juliacon.org/papers/eb04326e1de8fa819a3595b376508a40",
            false,
        ),
        (
            :Rodas4,
            "A 4th order A-stable stiffly stable Rosenbrock method with a stiff-aware 3rd order interpolant",
            "- E. Hairer, G. Wanner, Solving ordinary differential equations II, stiff and\n  differential-algebraic problems. Computational mathematics (2nd revised ed.), Springer (1996)",
            false,
        ),
        (
            :Rodas42,
            "A 4th order A-stable stiffly stable Rosenbrock method with a stiff-aware 3rd order interpolant",
            "- E. Hairer, G. Wanner, Solving ordinary differential equations II, stiff and\n  differential-algebraic problems. Computational mathematics (2nd revised ed.), Springer (1996)",
            false,
        ),
        (
            :Rodas4P,
            "4th order A-stable stiffly stable Rosenbrock method with a stiff-aware 3rd order interpolant. 4th order\non linear parabolic problems and 3rd order accurate on nonlinear parabolic problems (as opposed to\nlower if not corrected).",
            "- Steinebach, G., Rentrop, P., An adaptive method of lines approach for modelling flow and transport in rivers. \n  Adaptive method of lines , Wouver, A. Vande, Sauces, Ph., Schiesser, W.E. (ed.),S. 181-205,Chapman & Hall/CRC, 2001,\n- Steinebach, G., Order-reduction of ROW-methods for DAEs and method of lines  applications. \n  Preprint-Nr. 1741, FB Mathematik, TH Darmstadt, 1995.",
            false,
        ),
        (
            :Rodas4P2,
            "A 4th order L-stable stiffly stable Rosenbrock method with a stiff-aware 3rd order interpolant. 4th order\non linear parabolic problems and 3rd order accurate on nonlinear parabolic problems. It is an improvement\nof Rodas4P and in case of inexact Jacobians a second order W method.",
            "- Steinebach G., Improvement of Rosenbrock-Wanner Method RODASP, In: Reis T., Grundel S., Schöps S. (eds) \n  Progress in Differential-Algebraic Equations II. Differential-Algebraic Equations Forum. Springer, Cham., 165-184, 2020.",
            false,
        ),
        (
            :Rodas4PW,
            "An adaptation of Rodas4P 4th order L-stable Rosenbrock method into a W-method.",
            "- Steinebach G., in preparation, 2026.",
            true,
        ),
        (
            :Rodas5,
            "A 5th order A-stable stiffly stable Rosenbrock method with a stiff-aware 4th order interpolant.",
            "- Di Marzo G. RODAS5(4) – Méthodes de Rosenbrock d'ordre 5(4) adaptées aux problèmes\n  différentiels-algébriques. MSc mathematics thesis, Faculty of Science,\n  University of Geneva, Switzerland.",
            false,
        ),
        (
            :Rodas5P,
            "A 5th order A-stable stiffly stable Rosenbrock method with a stiff-aware 4th order interpolant.\nHas improved stability in the adaptive time stepping embedding.",
            "- Steinebach G. Construction of Rosenbrock–Wanner method Rodas5P and numerical benchmarks\n  within the Julia Differential Equations package.\n  In: BIT Numerical Mathematics, 63(2), 2023. doi:10.1007/s10543-023-00967-x",
            false,
        ),
        (
            :Rodas5Pe,
            "Variant of Rodas5P with modified embedded scheme.",
            "- Steinebach G. Rosenbrock methods within OrdinaryDiffEq.jl - Overview, recent developments and applications -\n  Preprint 2024. Proceedings of the JuliaCon Conferences.\n  https://proceedings.juliacon.org/papers/eb04326e1de8fa819a3595b376508a40",
            false,
        ),
        (
            :Rodas5Pr,
            "Variant of Rodas5P that also checks the residual of its interpolant at the step midpoint during adaptive solves with `calck = true`, on steps whose embedded error estimate is below one.\nFor endpoint-only output, pass `calck = true` with `dense = false, save_everystep = false` to keep this check.",
            "- Steinebach G. Rosenbrock methods within OrdinaryDiffEq.jl - Overview, recent developments and applications -\n  Preprint 2024. Proceedings of the JuliaCon Conferences.\n  https://proceedings.juliacon.org/papers/eb04326e1de8fa819a3595b376508a40",
            false,
        ),
        (
            :Rodas6P,
            "A 6th order A-stable stiffly stable Rosenbrock method with a stiff-aware 5th order interpolant.",
            "- Steinebach G. Construction of Rosenbrock–Wanner method Rodas6P.\n  to prepare, 2025",
            false,
        ),
    ]
    # Rosenbrock23/32 are low-order methods typically used on small/warm-up
    # problems where J evaluation is cheap and per-step overhead dominates.
    # Default them to max_jac_age = 1 which effectively disables reuse (the
    # age check in _rosenbrock_jac_reuse_decision triggers every step).
    # Users can still opt into reuse with an explicit max_jac_age kwarg.
    # Higher-order W-methods (Rodas23W, ROS34PW*, Rodas4PW)
    # keep the full reuse default which wins on PDE workloads.
    default_max_jac_age = (Alg === :Rosenbrock23 || Alg === :Rosenbrock32) ? 1 : 20
    @eval begin
        @doc $(
            is_W ?
                rosenbrock_wolfbrandt_docstring(desc, String(Alg), references = refs, with_step_limiter = true) :
                rosenbrock_docstring(desc, String(Alg), references = refs, with_step_limiter = true)
        ) struct $Alg{AD, F, StepLimiter, StageLimiter, CJ} <:
            OrdinaryDiffEqRosenbrockAdaptiveAlgorithm
            linsolve::F
            step_limiter!::StepLimiter
            stage_limiter!::StageLimiter
            autodiff::AD
            concrete_jac::CJ
            max_jac_age::Int
            jac_reuse_gamma_tol::Float64
            nonstructural_zeros::LinearSolve.NonstructuralZeros.T
        end
        $Alg(args::Vararg{Any, 7}) = $Alg(args..., LinearSolve.NonstructuralZeros.Auto)

        function $Alg(;
                autodiff = AutoForwardDiff(),
                concrete_jac = nothing,
                linsolve = nothing, nonstructural_zeros = LinearSolve.NonstructuralZeros.Auto,
                step_limiter! = trivial_limiter!,
                stage_limiter! = trivial_limiter!,
                max_jac_age = $default_max_jac_age, jac_reuse_gamma_tol = 0.03
            )
            autodiff = _fixup_ad(autodiff)
            return $Alg(
                linsolve, step_limiter!,
                stage_limiter!, autodiff,
                _unwrap_val(concrete_jac),
                max_jac_age, jac_reuse_gamma_tol, nonstructural_zeros
            )
        end
    end
end

"""
$(
    rosenbrock_wolfbrandt_docstring(
        """
        A 4th order L-stable Rosenbrock-W method (fixed step only).
        """,
        "RosenbrockW6S4OS",
        references = """
        https://doi.org/10.1016/j.cam.2009.09.017
        """
    )
)
"""
struct RosenbrockW6S4OS{AD, F, CJ} <:
    OrdinaryDiffEqRosenbrockAlgorithm
    linsolve::F
    autodiff::AD
    concrete_jac::CJ
    max_jac_age::Int
    jac_reuse_gamma_tol::Float64
    nonstructural_zeros::LinearSolve.NonstructuralZeros.T
end
RosenbrockW6S4OS(args::Vararg{Any, 5}) =
    RosenbrockW6S4OS(args..., LinearSolve.NonstructuralZeros.Auto)

function RosenbrockW6S4OS(;
        autodiff = AutoForwardDiff(),
        concrete_jac = nothing,
        linsolve = nothing, nonstructural_zeros = LinearSolve.NonstructuralZeros.Auto,
        max_jac_age = 20, jac_reuse_gamma_tol = 0.03
    )
    autodiff = _fixup_ad(autodiff)

    return RosenbrockW6S4OS(
        linsolve, autodiff,
        _unwrap_val(concrete_jac),
        max_jac_age, jac_reuse_gamma_tol, nonstructural_zeros
    )
end

# Documentation for Rosenbrock methods without step_limiter

for (Alg, desc, refs, is_W) in [
        (
            :ROS2,
            "A 2nd order L-stable Rosenbrock method with 2 internal stages.",
            "- J. G. Verwer et al. (1999): A second-order Rosenbrock method applied to photochemical dispersion problems\n  https://doi.org/10.1137/S1064827597326651",
            false,
        ),
        (
            :ROS2PR,
            "2nd order stiffly accurate Rosenbrock method with 3 internal stages with (Rinf=0).\nFor problems with medium stiffness the convergence behaviour is very poor and it is recommended to use\n[`ROS2S`](@ref) instead.",
            "- Rang, Joachim (2014): The Prothero and Robinson example:\n  Convergence studies for Runge-Kutta and Rosenbrock-Wanner methods.\n  https://doi.org/10.24355/dbbs.084-201408121139-0",
            false,
        ),
        (
            :ROS2S,
            "2nd order stiffly accurate Rosenbrock-Wanner W-method with 3 internal stages with B_PR consistent of order 2 with (Rinf=0).",
            "- Rang, Joachim (2014): The Prothero and Robinson example:\n  Convergence studies for Runge-Kutta and Rosenbrock-Wanner methods.\n  https://doi.org/10.24355/dbbs.084-201408121139-0",
            true,
        ),
        (
            :ROS3,
            "3rd order L-stable Rosenbrock method with 3 internal stages with an embedded strongly\nA-stable 2nd order method.",
            "- E. Hairer, G. Wanner, Solving ordinary differential equations II, stiff and\n  differential-algebraic problems. Computational mathematics (2nd revised ed.), Springer (1996)",
            false,
        ),
        (
            :ROS3PR,
            "3nd order stiffly accurate Rosenbrock method with 3 internal stages with B_PR consistent of order 3, which is strongly A-stable with Rinf~=-0.73.",
            "- Rang, Joachim (2014): The Prothero and Robinson example:\n  Convergence studies for Runge-Kutta and Rosenbrock-Wanner methods.\n  https://doi.org/10.24355/dbbs.084-201408121139-0",
            false,
        ),
        (
            :Scholz4_7,
            "3nd order stiffly accurate Rosenbrock method with 3 internal stages with B_PR consistent of order 3, which is strongly A-stable with Rinf~=-0.73.\nConvergence with order 4 for the stiff case, but has a poor accuracy.",
            "- Rang, Joachim (2014): The Prothero and Robinson example:\n  Convergence studies for Runge-Kutta and Rosenbrock-Wanner methods.\n  https://doi.org/10.24355/dbbs.084-201408121139-0",
            false,
        ),
        (
            :ROS34PW1a,
            "A 4th order L-stable Rosenbrock-W method.",
            "- Rang, Joachim and Angermann, L (2005): New Rosenbrock W-methods of order 3 for partial differential algebraic equations of index 1.\n  BIT Numerical Mathematics, 45, 761--787.",
            true,
        ),
        (
            :ROS34PW1b,
            "A 4th order L-stable Rosenbrock-W method.",
            "- Rang, Joachim and Angermann, L (2005): New Rosenbrock W-methods of order 3 for partial differential algebraic equations of index 1.\n  BIT Numerical Mathematics, 45, 761--787.",
            true,
        ),
        (
            :ROS34PW2,
            "A 4th order stiffy accurate Rosenbrock-W method for PDAEs.",
            "- Rang, Joachim and Angermann, L (2005): New Rosenbrock W-methods of order 3 for partial differential algebraic equations of index 1.\n  BIT Numerical Mathematics, 45, 761--787.",
            true,
        ),
        (
            :ROS34PW3,
            "A 4th order strongly A-stable (Rinf~0.63) Rosenbrock-W method.",
            "- Rang, Joachim and Angermann, L (2005): New Rosenbrock W-methods of order 3 for partial differential algebraic equations of index 1.\n  BIT Numerical Mathematics, 45, 761--787.",
            true,
        ),
        (
            :ROS34PRw,
            "3rd order stiffly accurate Rosenbrock-Wanner W-method with 4 internal stages,\nB_PR consistent of order 2.\nThe order of convergence decreases if medium stiff problems are considered.",
            "- Joachim Rang, Improved traditional Rosenbrock–Wanner methods for stiff ODEs and DAEs,\n  Journal of Computational and Applied Mathematics,\n  https://doi.org/10.1016/j.cam.2015.03.010",
            true,
        ),
        (
            :ROS3PRL,
            "3rd order stiffly accurate Rosenbrock method with 4 internal stages,\nB_PR consistent of order 2 with Rinf=0.\nThe order of convergence decreases if medium stiff problems are considered, but it has good results for very stiff cases.",
            "- Rang, Joachim (2014): The Prothero and Robinson example:\n  Convergence studies for Runge-Kutta and Rosenbrock-Wanner methods.\n  https://doi.org/10.24355/dbbs.084-201408121139-0",
            false,
        ),
        (
            :ROS3PRL2,
            "3rd order stiffly accurate Rosenbrock method with 4 internal stages,\nB_PR consistent of order 3.\nThe order of convergence does NOT decreases if medium stiff problems are considered as it does for [`ROS3PRL`](@ref).",
            "- Rang, Joachim (2014): The Prothero and Robinson example:\n  Convergence studies for Runge-Kutta and Rosenbrock-Wanner methods.\n  https://doi.org/10.24355/dbbs.084-201408121139-0",
            false,
        ),
        (
            :ROK4a,
            "4rd order L-stable Rosenbrock-Krylov method with 4 internal stages,\nwith a 3rd order embedded method which is strongly A-stable with Rinf~=0.55. (when using exact Jacobians)",
            "- Tranquilli, Paul and Sandu, Adrian (2014):\n  Rosenbrock--Krylov Methods for Large Systems of Differential Equations\n  https://doi.org/10.1137/130923336",
            true,
        ),
        (
            :RosShamp4,
            "An A-stable 4th order Rosenbrock method.",
            "- L. F. Shampine, Implementation of Rosenbrock Methods, ACM Transactions on\n  Mathematical Software (TOMS), 8: 2, 93-113. doi:10.1145/355993.355994",
            false,
        ),
        (
            :Veldd4,
            "A 4th order D-stable Rosenbrock method.",
            "- van Veldhuizen, D-stability and Kaps-Rentrop-methods, M. Computing (1984) 32: 229.\n  doi:10.1007/BF02243574",
            false,
        ),
        (
            :Velds4,
            "A 4th order A-stable Rosenbrock method.",
            "- van Veldhuizen, D-stability and Kaps-Rentrop-methods, M. Computing (1984) 32: 229.\n  doi:10.1007/BF02243574",
            true,
        ),
        (
            :GRK4T,
            "An efficient 4th order Rosenbrock method.",
            "- Kaps, P. & Rentrop, Generalized Runge-Kutta methods of order four with stepsize control\n  for stiff ordinary differential equations. P. Numer. Math. (1979) 33: 55. doi:10.1007/BF01396495",
            false,
        ),
        (
            :GRK4A,
            "An A-stable 4th order Rosenbrock method. Essentially \"anti-L-stable\" but efficient.",
            "- Kaps, P. & Rentrop, Generalized Runge-Kutta methods of order four with stepsize control\n  for stiff ordinary differential equations. P. Numer. Math. (1979) 33: 55. doi:10.1007/BF01396495",
            false,
        ),
        (
            :Ros4LStab,
            "A 4th order A-stable stiffly stable Rosenbrock method with a stiff-aware 3rd order interpolant",
            "- E. Hairer, G. Wanner, Solving ordinary differential equations II, stiff and\n  differential-algebraic problems. Computational mathematics (2nd revised ed.), Springer (1996)",
            false,
        ),
    ]
    @eval begin
        @doc $(
            is_W ?
                rosenbrock_wolfbrandt_docstring(
                    desc, String(Alg), references = refs, with_step_limiter = false
                ) :
                rosenbrock_docstring(desc, String(Alg), references = refs, with_step_limiter = false)
        ) struct $Alg{AD, F, CJ} <:
            OrdinaryDiffEqRosenbrockAdaptiveAlgorithm
            linsolve::F
            autodiff::AD
            concrete_jac::CJ
            max_jac_age::Int
            jac_reuse_gamma_tol::Float64
            nonstructural_zeros::LinearSolve.NonstructuralZeros.T
        end
        $Alg(args::Vararg{Any, 5}) = $Alg(args..., LinearSolve.NonstructuralZeros.Auto)

        function $Alg(;
                autodiff = AutoForwardDiff(),
                concrete_jac = nothing,
                linsolve = nothing, nonstructural_zeros = LinearSolve.NonstructuralZeros.Auto,
                max_jac_age = 20, jac_reuse_gamma_tol = 0.03
            )
            autodiff = _fixup_ad(autodiff)

            return $Alg(
                linsolve, autodiff,
                _unwrap_val(concrete_jac),
                max_jac_age, jac_reuse_gamma_tol, nonstructural_zeros
            )
        end
    end
end

################################################################################
# HybridExplicitImplicitRK — generic tableau-based hybrid explicit/linear-implicit method
################################################################################

"""
    HybridExplicitImplicitRK(
        tab; order, autodiff = AutoForwardDiff(),
        concrete_jac = nothing, linsolve = nothing,
        nonstructural_zeros = LinearSolve.NonstructuralZeros.Auto,
        step_limiter! = trivial_limiter!, stage_limiter! = trivial_limiter!,
        max_jac_age = 20, jac_reuse_gamma_tol = 0.03
    )

Generic tableau-based hybrid explicit/linear-implicit Runge-Kutta method for
semi-explicit index-1 DAEs. Differential variables are advanced with explicit
Runge-Kutta stages while algebraic variables are handled by Rosenbrock-type
linear-implicit stages, so only the algebraic Jacobian block needs
factorization. For pure ODEs (no algebraic constraints), the method reduces to
the underlying explicit Runge-Kutta scheme. The tableau `tab` supplies the
coefficients and `order` the classical order of the pair; `Tsit5DA` is the
provided instantiation based on the Tsit5 tableau.

The concrete method is determined by the tableau `tab` (e.g. `Tsit5DATableau`)
together with its adaptive `order`; `Tsit5DA` is the provided instance of this
algorithm.

# Arguments

  - `tab`: tableau constructor `(T, T2) -> tableau` holding the explicit
    coefficients, the linear-implicit (Gamma) coefficients, the embedded-error
    weights, and the dense output coefficients.
  - `order`: the order of accuracy of the method described by `tab`, used for
    adaptive time stepping.

# Keyword Arguments

  - `autodiff`: AD backend used for the Jacobian of the algebraic block, an
    `ADTypes.AbstractADType` (defaults to `AutoForwardDiff()`).
  - `concrete_jac`: whether a concrete Jacobian is materialized for the linear
    solver (defaults to `nothing`, letting the linear solver decide).
  - `linsolve`: LinearSolve.jl algorithm for the linear-implicit stages
    (defaults to `nothing`, i.e. the default linear solver).
  - `nonstructural_zeros`: policy for stored zeros in sparse linear solves. Use
    `LinearSolve.NonstructuralZeros.None` to preserve the stored pattern.
  - `step_limiter!`, `stage_limiter!`: limiter functions applied after each step
    / explicit stage (default `trivial_limiter!`).
  - `max_jac_age`, `jac_reuse_gamma_tol`: Jacobian-reuse tuning knobs shared
    with the other Rosenbrock algorithm constructors. Jacobian reuse currently
    activates only for W-methods on non-mass-matrix problems, so for this
    method the Jacobian is recomputed every step regardless of these values.

References:

  - Steinebach G., Rodas6P and Tsit5DA - two new Rosenbrock-type methods for
    DAEs. arXiv:2511.21252, 2025.
"""
struct HybridExplicitImplicitRK{TabType, AD, F, StepLimiter, StageLimiter, CJ} <:
    OrdinaryDiffEqRosenbrockAdaptiveAlgorithm
    tab::TabType
    order::Int
    linsolve::F
    step_limiter!::StepLimiter
    stage_limiter!::StageLimiter
    autodiff::AD
    concrete_jac::CJ
    max_jac_age::Int
    jac_reuse_gamma_tol::Float64
    nonstructural_zeros::LinearSolve.NonstructuralZeros.T
end

HybridExplicitImplicitRK(args::Vararg{Any, 9}) =
    HybridExplicitImplicitRK(args..., LinearSolve.NonstructuralZeros.Auto)

function HybridExplicitImplicitRK(
        tab;
        order,
        autodiff = AutoForwardDiff(),
        concrete_jac = nothing,
        linsolve = nothing, nonstructural_zeros = LinearSolve.NonstructuralZeros.Auto,
        step_limiter! = trivial_limiter!,
        stage_limiter! = trivial_limiter!,
        max_jac_age = 20, jac_reuse_gamma_tol = 0.03
    )
    autodiff = _fixup_ad(autodiff)
    return HybridExplicitImplicitRK(
        tab, order, linsolve, step_limiter!,
        stage_limiter!, autodiff,
        _unwrap_val(concrete_jac),
        max_jac_age, jac_reuse_gamma_tol, nonstructural_zeros
    )
end

# Keyword-only constructor for remake support
function HybridExplicitImplicitRK(;
        tab,
        order,
        autodiff = AutoForwardDiff(),
        concrete_jac = nothing,
        linsolve = nothing, nonstructural_zeros = LinearSolve.NonstructuralZeros.Auto,
        step_limiter! = trivial_limiter!,
        stage_limiter! = trivial_limiter!,
        max_jac_age = 20, jac_reuse_gamma_tol = 0.03
    )
    return HybridExplicitImplicitRK(
        tab;
        order, autodiff, concrete_jac,
        linsolve, step_limiter!, stage_limiter!,
        max_jac_age, jac_reuse_gamma_tol, nonstructural_zeros
    )
end

"""
A 12-stage order 5(4) hybrid explicit/linear-implicit method for semi-explicit index-1 DAEs.
Differential variables are treated explicitly (like Tsit5), algebraic variables use Rosenbrock-type
linear-implicit stages. Only the small algebraic Jacobian block needs factorization.
For pure ODEs (no algebraic constraints), reduces to an explicit Runge-Kutta method.

References:
- Steinebach G., Rodas6P and Tsit5DA - two new Rosenbrock-type methods for DAEs.
  arXiv:2511.21252, 2025.
"""
Tsit5DA(; kwargs...) = HybridExplicitImplicitRK(Tsit5DATableau; order = 5, kwargs...)

OrdinaryDiffEqCore.has_stage_limiter(
    ::Union{
        GRK4A, GRK4T, ROK4a, ROS2, ROS2PR, ROS2S, ROS3, ROS34PRw, ROS34PW1a, ROS34PW1b,
        ROS34PW2, ROS34PW3, ROS3P, ROS3PR, ROS3PRL, ROS3PRL2, Rodas23W, Rodas3, Rodas3P,
        Rodas3d, Rodas4, Rodas42, Rodas4P, Rodas4P2, Rodas4PW, Rodas5, Rodas5P, Rodas5Pe,
        Rodas5Pr, Rodas6P, Ros4LStab, RosShamp4, Rosenbrock23, Rosenbrock32,
        RosenbrockW6S4OS, Scholz4_7, Veldd4, Velds4,
    },
) = true


if isdefined(SciMLBase, :alg_spec) && isdefined(SciMLBase, :ODEAlgSpec)
    SciMLBase.alg_spec(::Type{<:Rosenbrock23}) = SciMLBase.ODEAlgSpec(
        id = :rosenbrock23,
        name = "Rosenbrock23",
        families = (:rosenbrock,),
        domains = (:stiff,),
        coverage = :core,
        roles = (:reference,),
        dense = true,
        static = true,
        autodiff = true,
        mass_matrix = true,
        applicable = ctx -> !ctx.has_mass_matrix || ctx.mass_matrix_structure === :diagonal ?
            true : (false, "Rosenbrock23 only supports diagonal mass matrices"),
    )

    SciMLBase.alg_spec(::Type{<:Rodas4P}) = SciMLBase.ODEAlgSpec(
        id = :rodas4p,
        name = "Rodas4P",
        families = (:rosenbrock,),
        domains = (:stiff,),
        coverage = :recommended,
        dense = true,
        static = true,
        autodiff = true,
        mass_matrix = true,
    )

    SciMLBase.alg_spec(::Type{<:Rodas5P}) = SciMLBase.ODEAlgSpec(
        id = :rodas5p,
        name = "Rodas5P",
        families = (:rosenbrock,),
        domains = (:stiff,),
        coverage = :core,
        roles = (:recommended, :reference),
        dense = true,
        static = true,
        autodiff = true,
        mass_matrix = true,
    )

    SciMLBase.alg_spec(::Type{<:Rosenbrock32}) = SciMLBase.ODEAlgSpec(
        id = :rosenbrock32,
        name = "Rosenbrock32",
        families = (:rosenbrock,),
        domains = (:stiff,),
        coverage = :comprehensive,
        dense = true,
        static = true,
        autodiff = true,
        mass_matrix = true,
        applicable = ctx -> !ctx.has_mass_matrix || ctx.mass_matrix_structure === :diagonal ?
            true : (false, "Rosenbrock32 only supports diagonal mass matrices"),
    )

    SciMLBase.alg_spec(::Type{<:Rodas4}) = SciMLBase.ODEAlgSpec(
        id = :rodas4,
        name = "Rodas4",
        families = (:rosenbrock,),
        domains = (:stiff,),
        coverage = :comprehensive,
        dense = true,
        static = true,
        autodiff = true,
        mass_matrix = true,
    )

    SciMLBase.alg_spec(::Type{<:Rodas5}) = SciMLBase.ODEAlgSpec(
        id = :rodas5,
        name = "Rodas5",
        families = (:rosenbrock,),
        domains = (:stiff,),
        coverage = :comprehensive,
        dense = true,
        static = true,
        autodiff = true,
        mass_matrix = true,
    )
end
