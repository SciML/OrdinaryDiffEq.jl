using OrdinaryDiffEqSDIRK, OrdinaryDiffEqBDF, OrdinaryDiffEqRosenbrock, Test,
    LinearAlgebra, LinearSolve, ADTypes, SciMLBase
using OrdinaryDiffEqNonlinearSolve: NonlinearSolveAlg
using NonlinearSolve: NewtonRaphson
using SimpleNonlinearSolve: SimpleNewtonRaphson, SimpleTrustRegion

A = 0.005 * [0.5 0.4 0.8; 0.6 0.2 0.5; 0.2 0.7 0.3]
rn = (du, u, p, t) -> begin
    mul!(du, A, u)
end
u0 = [0.3, 0.6, 0.9]
prob = ODEProblem(rn, u0, (0, 50.0))

# Preconditioners for the new interface: precs(A, p) -> (Pl, Pr)
# where p = (du, u, params, t) is passed through the LinearProblem
function precsl(A, p)
    Pl = lu(convert(AbstractMatrix, A), check = false)
    return Pl, I
end

function precsr(A, p)
    Pr = lu(convert(AbstractMatrix, A), check = false)
    return I, Pr
end

function precslr(A, p)
    # For A = Q*R, the two-sided preconditioned operator Q' * A / R is the identity.
    F = qr(convert(AbstractMatrix, A))
    return F.Q, UpperTriangular(F.R)
end

sol = @test_nowarn solve(prob, TRBDF2(autodiff = AutoFiniteDiff()));
@test length(sol.t) < 20
sol = @test_nowarn solve(
    prob,
    TRBDF2(autodiff = AutoFiniteDiff(), linsolve = KrylovJL_GMRES())
);
@test length(sol.t) < 20
solref = @test_nowarn solve(
    prob,
    TRBDF2(
        autodiff = AutoFiniteDiff(), linsolve = KrylovJL_GMRES(),
        smooth_est = false
    )
);
@test length(sol.t) < 20
sol = @test_nowarn solve(
    prob,
    TRBDF2(
        autodiff = AutoFiniteDiff(),
        linsolve = KrylovJL_GMRES(precs = precsl),
        smooth_est = false, concrete_jac = true
    )
);
@test length(sol.t) < 20
sol = @test_nowarn solve(
    prob,
    TRBDF2(
        autodiff = AutoFiniteDiff(),
        linsolve = KrylovJL_GMRES(precs = precsr),
        smooth_est = false, concrete_jac = true
    )
);
@test length(sol.t) < 20
sol = @test_nowarn solve(
    prob,
    TRBDF2(
        autodiff = AutoFiniteDiff(),
        linsolve = KrylovJL_GMRES(precs = precslr),
        smooth_est = false, concrete_jac = true
    )
);
@test length(sol.t) < 20
sol = @test_nowarn solve(
    prob,
    QNDF(
        autodiff = AutoFiniteDiff(), linsolve = KrylovJL_GMRES(),
        concrete_jac = true
    )
);
@test length(sol.t) < 25
sol = @test_nowarn solve(
    prob,
    Rosenbrock23(
        autodiff = AutoFiniteDiff(),
        linsolve = KrylovJL_GMRES(precs = precslr),
        concrete_jac = true
    )
);
@test length(sol.t) < 20
sol = @test_nowarn solve(
    prob,
    Rodas4(
        autodiff = AutoFiniteDiff(),
        linsolve = KrylovJL_GMRES(precs = precslr),
        concrete_jac = true
    )
);
@test length(sol.t) < 20

sol = @test_nowarn solve(prob, TRBDF2(autodiff = AutoFiniteDiff()));
@test length(sol.t) < 20
sol = @test_nowarn solve(
    prob, TRBDF2(autodiff = AutoFiniteDiff(), linsolve = KrylovJL_GMRES())
);
@test length(sol.t) < 20
sol = @test_nowarn solve(
    prob,
    TRBDF2(
        autodiff = AutoFiniteDiff(), linsolve = KrylovJL_GMRES(),
        smooth_est = false
    )
);
@test length(sol.t) < 20
sol = @test_nowarn solve(
    prob,
    TRBDF2(
        autodiff = AutoFiniteDiff(),
        linsolve = KrylovJL_GMRES(precs = precsl),
        smooth_est = false, concrete_jac = true
    )
);
@test length(sol.t) < 20
sol = @test_nowarn solve(
    prob,
    TRBDF2(
        autodiff = AutoFiniteDiff(),
        linsolve = KrylovJL_GMRES(precs = precsr),
        smooth_est = false, concrete_jac = true
    )
);
@test length(sol.t) < 20
sol = @test_nowarn solve(
    prob,
    TRBDF2(
        autodiff = AutoFiniteDiff(),
        linsolve = KrylovJL_GMRES(precs = precslr),
        smooth_est = false, concrete_jac = true
    )
);
@test length(sol.t) < 20
sol = @test_nowarn solve(
    prob,
    QNDF(
        autodiff = AutoFiniteDiff(), linsolve = KrylovJL_GMRES(),
        concrete_jac = true
    )
);
@test length(sol.t) < 25
sol = @test_nowarn solve(
    prob,
    Rosenbrock23(
        autodiff = AutoFiniteDiff(),
        linsolve = KrylovJL_GMRES(precs = precslr),
        concrete_jac = true
    )
);
@test length(sol.t) < 20
sol = @test_nowarn solve(
    prob,
    Rodas4(
        autodiff = AutoFiniteDiff(),
        linsolve = KrylovJL_GMRES(precs = precslr),
        concrete_jac = true
    )
);
@test length(sol.t) < 20

sol = @test_nowarn solve(
    prob,
    TRBDF2(
        autodiff = AutoFiniteDiff(),
        nlsolve = NonlinearSolveAlg(NewtonRaphson())
    )
);
@test length(sol.t) < 20
let integ = init(
        prob,
        TRBDF2(
            autodiff = AutoFiniteDiff(),
            nlsolve = NonlinearSolveAlg(NewtonRaphson())
        )
    )
    @test integ.cache.nlsolver.cache.weight !== nothing
    step!(integ)
    @test !iszero(integ.cache.nlsolver.cache.weight)
end

sol = @test_nowarn solve(
    prob,
    TRBDF2(
        autodiff = AutoFiniteDiff(),
        linsolve = KrylovJL_GMRES(),
        nlsolve = NonlinearSolveAlg(NewtonRaphson(autodiff = AutoFiniteDiff())),
        concrete_jac = true
    )
);
@test length(sol.t) < 20
let integ = init(
        prob,
        TRBDF2(
            autodiff = AutoFiniteDiff(),
            linsolve = KrylovJL_GMRES(),
            nlsolve = NonlinearSolveAlg(NewtonRaphson(autodiff = AutoFiniteDiff())),
            concrete_jac = true
        )
    )
    @test integ.cache.nlsolver.cache.weight !== nothing
    step!(integ)
    @test !iszero(integ.cache.nlsolver.cache.weight)
end

using StaticArrays
vdp_static(u, p, t) = SVector(u[2], p[1] * ((1 - u[1]^2) * u[2] - u[1]))
step_allocs(integ) = @allocated step!(integ)
let
    prob = ODEProblem(
        vdp_static, SVector(2.0, 0.0), (0.0, 1.0), SVector(1.0e3)
    )
    solref = solve(prob, TRBDF2(); reltol = 1.0e-8, abstol = 1.0e-10)
    for inner in (
            SimpleNewtonRaphson(; autodiff = AutoForwardDiff()),
            SimpleTrustRegion(; autodiff = AutoForwardDiff()),
        )
        integ = init(
            prob,
            TRBDF2(nlsolve = NonlinearSolveAlg(inner), concrete_jac = true);
            reltol = 1.0e-8, abstol = 1.0e-10, save_everystep = false
        )
        @test integ.cache.nlsolver.cache.W isa Base.RefValue
        for _ in 1:50
            step!(integ)
        end
        step_allocs(integ)  # compile the measurement wrapper itself
        @test step_allocs(integ) == 0
        sol = solve!(integ)
        @test SciMLBase.successful_retcode(sol.retcode)
        @test maximum(abs.(sol.u[end] .- solref.u[end])) < 1.0e-3
        @test 0 < sol.stats.njacs < sol.stats.nw
        @test 0 < sol.stats.nw < sol.stats.nnonliniter
    end
end
