using OrdinaryDiffEqStabilizedRK
using SciMLBase: successful_retcode
using Test
using Unitful

@testset "Unitful time" begin
    decay(u, p, t) = -u / 1.0u"s"
    decay!(du, u, p, t) = (du .= decay(u, p, t))
    @testset "$(nameof(typeof(alg)))" for alg in (
            ROCK2(), ROCK4(), RKC(), RKMC2(), ESERK4(), ESERK5(), SERK2(),
            TSRKC2(), TSRKC3(), RKL1(), RKL2(), RKG1(), RKG2(),
        )
        @testset "$f, initial state $u0" for f in (decay, decay!), u0 in ([0.0], [1.0])
            prob = ODEProblem(f, u0, (0.0u"ms", 1000.0u"ms"))
            integ = init(prob, alg; dt = 10.0u"ms", abstol = 1.0e-8, reltol = 1.0e-6)
            step!(integ)
            # The spectral radius is 0.001 per millisecond, inflated by 20%.
            @test integ.eigen_est ≈ 0.0012 rtol = 0.01
            sol = solve!(integ)
            @test successful_retcode(sol)
            @test sol.u[end] ≈ exp(-1) * u0 rtol = 1.0e-3
        end
    end
end
