using DiffEqBase, SciMLBase, Test
using ForwardDiff: ForwardDiff

dae_residual!(out, du, u, p, t) = (out .= du .+ p[1] .* u; nothing)
dae_other_residual!(out, du, u, p, t) = (out .= du .- p[1] .* u; nothing)
dae_residual(du, u, p, t) = du .+ p[1] .* u
dae_jac!(J, du, u, p, gamma, t) = (J[1, 1] = p[1] + gamma; nothing)

@testset "DAE residual promotion" begin
    u, du, p, t = [2.0], [3.0], [4.0], 0.0
    tspan = (t, 1.0)
    Wrapper = DiffEqBase.FunctionWrappersWrappers.FunctionWrappersWrapper

    @testset "Specialization $spec, ForwardDiff $forwarddiff" for spec in (
                SciMLBase.AutoSpecialize, SciMLBase.AutoDePSpecialize,
                SciMLBase.FunctionWrapperSpecialize,
            ), forwarddiff in (Val(false), Val(true))
        f = DAEFunction{true, spec}(dae_residual!; jac = dae_jac!, jac_prototype = zeros(Float32, 1, 1))
        g = DAEFunction{true, spec}(dae_other_residual!; jac = dae_jac!, jac_prototype = zeros(Float32, 1, 1))
        wrapped, p_out = DiffEqBase.promote_f(f, Val(spec), u, p, t, forwarddiff, Val(3))
        other, _ = DiffEqBase.promote_f(g, Val(spec), u, p, t, forwarddiff, Val(3))
        @test wrapped.f isa Wrapper
        @test typeof(wrapped) === typeof(other)
        @test wrapped.jac === dae_jac!
        @test wrapped.jac_prototype isa Matrix{Float64}
        @test p_out === p
        @test SciMLBase.unwrapped_f(wrapped.f) === dae_residual!
        out = similar(u)
        wrapped(out, du, u, p, t)
        @test out == [11.0]
        other(out, du, u, p, t)
        @test out == [-5.0]
        if forwarddiff === Val(true)
            Dual = ForwardDiff.Dual{ForwardDiff.Tag{DiffEqBase.OrdinaryDiffEqTag, Float64}}
            dual_u = [Dual(2.0, 1.0, 0.0, 2.0)]
            dual_du = [Dual(3.0, 0.0, 1.0, 3.0)]
            dual_out = similar(dual_u)
            wrapped(dual_out, dual_du, dual_u, p, t)
            @test ForwardDiff.value(only(dual_out)) == 11.0
            @test Tuple(ForwardDiff.partials(only(dual_out))) == (4.0, 1.0, 11.0)
            wrapped(dual_out, du, dual_u, p, t)
            @test Tuple(ForwardDiff.partials(only(dual_out))) == (4.0, 0.0, 8.0)
            wrapped(dual_out, dual_du, u, p, t)
            @test Tuple(ForwardDiff.partials(only(dual_out))) == (0.0, 1.0, 3.0)
        end
    end

    for prob in (
            DAEProblem{true, SciMLBase.FullSpecialize}(dae_residual!, du, u, tspan, p),
            DAEProblem{true, SciMLBase.NoSpecialize}(dae_residual!, du, u, tspan, p),
            DAEProblem{false}(dae_residual, du, u, tspan, p),
            DAEProblem{true, SciMLBase.AutoSpecialize}(dae_residual!, view(du, :), u, tspan, p),
        )
        cprob = DiffEqBase.get_concrete_problem(prob, true)
        @test cprob.f.f === prob.f.f
        out = similar(u)
        if SciMLBase.isinplace(prob)
            cprob.f(out, cprob.du0, cprob.u0, cprob.p, t)
        else
            out = cprob.f(cprob.du0, cprob.u0, cprob.p, t)
        end
        @test out == [11.0]
    end
end
