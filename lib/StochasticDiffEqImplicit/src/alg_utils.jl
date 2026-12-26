alg_order(alg::ImplicitEM) = 1 // 2
alg_order(alg::ImplicitEulerHeun) = 1 // 2
alg_order(alg::ImplicitRKMil) = 1 // 1
alg_order(alg::ISSEM) = 1 // 2
alg_order(alg::ISSEulerHeun) = 1 // 2
alg_order(alg::SKenCarp) = 2 // 1

default_controller(QT, alg::ImplicitEM) = PIController(QT, alg)
default_controller(QT, alg::ImplicitEulerHeun) = PIController(QT, alg)
default_controller(QT, alg::ImplicitRKMil) = PIController(QT, alg)
default_controller(QT, alg::ISSEM) = PIController(QT, alg)
default_controller(QT, alg::ISSEulerHeun) = PIController(QT, alg)
default_controller(QT, alg::SKenCarp) = PIController(QT, alg)

supports_regular_jumps(::ImplicitEM) = true
isadaptive(prob::JumpProblem, alg::ImplicitEM) = false
alg_compatible(prob::SciMLBase.AbstractSDEProblem, alg::ImplicitEM) = true
alg_compatible(prob::SciMLBase.AbstractSDEProblem, alg::ImplicitEulerHeun) = true
alg_compatible(prob::SciMLBase.AbstractSDEProblem, alg::ISSEM) = true
alg_compatible(prob::SciMLBase.AbstractSDEProblem, alg::ISSEulerHeun) = true
alg_compatible(prob::SciMLBase.AbstractSDEProblem, alg::SKenCarp) = true
function alg_compatible(prob::SciMLBase.AbstractSDEProblem, alg::ImplicitRKMil)
    return is_diagonal_noise(prob)
end

alg_needs_extra_process(alg::SKenCarp) = true

# SKenCarp is the IMEX member of this library: `perform_step!` treats `f.f1` implicitly and
# adds `f.f2` through the explicit stages `k1`-`k4`. Without this, `nlsolve_f` hands the
# nonlinear solver the whole `SplitSDEFunction` (`f1 + f2`), so `f2` is counted twice and the
# step is inconsistent at every `dt`.
issplit(alg::SKenCarp) = true

function SciMLBase.alg_interpretation(
        alg::ImplicitRKMil{
            AD,
            F,
            N,
            T2,
            T3,
            interpretation,
            CJ,
        }
    ) where {AD, F, N, T2, T3, interpretation, CJ}
    return interpretation
end

function SciMLBase.alg_interpretation(alg::ImplicitEulerHeun)
    return SciMLBase.AlgorithmInterpretation.Stratonovich
end
