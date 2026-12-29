using OrdinaryDiffEqDifferentiation, OrdinaryDiffEqBDF, DiffEqBase, SciMLBase, ADTypes, Test
using OrdinaryDiffEqDifferentiation: prepare_ADType

# A despecialized (wrapped) residual must be differentiated with chunk size 1 for every
# state length, for `DAEFunction` exactly as for `ODEFunction`; otherwise the chunk chosen
# from `length(u)` ends up in the nonlinear solver's Jacobian config and the whole DFBDF
# step recompiles for every new problem size.
function resid!(out, du, u, p, t)
    n = length(u)
    dx = 1 / (n - 1)
    out[1] = u[1]
    out[n] = u[n]
    @inbounds for i in 2:(n - 1)
        out[i] = du[i] - p.α * (u[i + 1] - 2u[i] + u[i - 1]) / dx^2
    end
    return nothing
end
function heat_dae(n, specialize)
    dx = 1 / (n - 1)
    u0 = [sin(π * (i - 1) * dx) for i in 1:n]
    du0 = [0.0; [(u0[i + 1] - 2u0[i] + u0[i - 1]) / dx^2 for i in 2:(n - 1)]; 0.0]
    return DAEProblem{true, specialize}(
        resid!, du0, u0, (0.0, 0.1), (; α = 1.0);
        differential_vars = [false; trues(n - 2); false]
    )
end

@testset "AD preparation for wrapped DAEFunction" begin
    for specialize in (SciMLBase.AutoSpecialize, SciMLBase.AutoDespecialize), n in (8, 12)
        prob = heat_dae(n, specialize)
        for (requested, CS) in ((AutoForwardDiff(), 1), (AutoForwardDiff(chunksize = 3), 3))
            alg = DFBDF(; autodiff = requested)
            cprob = DiffEqBase.get_concrete_problem(prob, true; alg)
            @test cprob.f.f isa DiffEqBase.FunctionWrappersWrappers.FunctionWrappersWrapper
            @test prepare_ADType(requested, cprob, cprob.u0, cprob.p, true) isa AutoForwardDiff{CS}
            sparse_ad = AutoSparse(requested)
            prepared = prepare_ADType(sparse_ad, cprob, cprob.u0, cprob.p, true)
            @test ADTypes.dense_ad(prepared) isa AutoForwardDiff{CS}
        end

        complex_ad = AutoFiniteDiff(fdtype = Val(:complex))
        alg = DFBDF(; autodiff = complex_ad)
        cprob = DiffEqBase.get_concrete_problem(prob, true; alg)
        prepared = @test_logs (:warn, r"fdtype complex is not compatible") prepare_ADType(
            complex_ad, cprob, cprob.u0, cprob.p, true
        )
        @test prepared.fdtype === Val(:forward)
    end
end

@testset "DFBDF integrator type is independent of the state length" begin
    integs = map((8, 12)) do n
        init(heat_dae(n, SciMLBase.AutoDespecialize), DFBDF(); initializealg = BrownFullBasicInit())
    end
    @test typeof(integs[1]) === typeof(integs[2])
    @test typeof(integs[1].cache) === typeof(integs[2].cache)
    for integ in integs
        sol = solve!(integ)
        @test SciMLBase.successful_retcode(sol)
    end
end

@testset "NoSpecialize is differentiated with chunk size 1" begin
    heat!(du, u, p, t) = (du .= -u; du[2:(end - 1)] .+= u[1:(end - 2)] .+ u[3:end]; nothing)
    nospec(n) = ODEProblem{true, SciMLBase.NoSpecialize}(heat!, ones(n), (0.0, 1.0))
    prob = nospec(12)
    @test prepare_ADType(AutoForwardDiff(), prob, prob.u0, prob.p, true) isa AutoForwardDiff{1}
    @test prepare_ADType(AutoForwardDiff(chunksize = 4), prob, prob.u0, prob.p, true) isa
        AutoForwardDiff{4}
    integs = map(n -> init(nospec(n), FBDF()), (8, 12))
    @test typeof(integs[1].cache) === typeof(integs[2].cache)
    for integ in integs
        @test SciMLBase.successful_retcode(solve!(integ))
    end
end
