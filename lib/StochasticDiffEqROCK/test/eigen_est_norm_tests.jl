using StochasticDiffEqROCK, Test
import SciMLBase

# The number of stages depends on the eigenvalue of the Jacobian, not on `internalnorm`,
# which measures errors. A user-supplied estimate may be negative.
@testset "Stages with a custom internalnorm: $(nameof(typeof(alg)))" for alg in (
        SROCK1(; eigen_est = integrator -> integrator.eigen_est = -100.0),
        SROCK2(; eigen_est = integrator -> integrator.eigen_est = -100.0),
        SROCKEM(; eigen_est = integrator -> integrator.eigen_est = -100.0),
        SROCKEM(; strong_order_1 = false, eigen_est = integrator -> integrator.eigen_est = -100.0),
        SKSROCK(; eigen_est = integrator -> integrator.eigen_est = -100.0),
        TangXiaoSROCK2(; eigen_est = integrator -> integrator.eigen_est = -100.0),
        KomBurSROCK2(; eigen_est = integrator -> integrator.eigen_est = -100.0),
        SROCKC2(; eigen_est = integrator -> integrator.eigen_est = -100.0),
    )
    # The number of evaluations of `f` in a step depends on the number of stages
    function count_f(iip; kwargs...)
        nf = Ref(0)
        f!(du, u, p, t) = (nf[] += 1; du .= -100 .* u; nothing)
        f(u, p, t) = (nf[] += 1; -100 .* u)
        g!(du, u, p, t) = (du .= 0.1 .* u; nothing)
        g(u, p, t) = 0.1 .* u
        prob = iip ? SDEProblem(f!, g!, [1.0], (0.0, 1.0)) : SDEProblem(f, g, [1.0], (0.0, 1.0))
        integrator = init(prob, alg; dt = 0.1, adaptive = false, seed = 1, kwargs...)
        nf[] = 0
        step!(integrator)
        return nf[]
    end
    for iip in (true, false)
        @test count_f(iip; internalnorm = (u, t) -> 100 * maximum(abs, u)) == count_f(iip)
    end
end
