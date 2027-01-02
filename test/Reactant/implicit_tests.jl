using LinearAlgebra: mul!
using OrdinaryDiffEqRosenbrock: Rosenbrock23, Rodas5P
using OrdinaryDiffEqSDIRK: TRBDF2, KenCarp4
using SciMLBase: ODEFunction, ODEProblem, ReturnCode, solve
using Reactant
using Test

function stiff_rhs!(du, u, A, t)
    mul!(du, A, u)
    return nothing
end

function stiff_jac!(J, u, A, t)
    J .= A
    return nothing
end

function _implicit_endpoint(fn, alg, u, A)
    prob = ODEProblem(fn, u, (0.0, 0.5), A)
    sol = solve(prob, alg; abstol = 1.0e-8, reltol = 1.0e-6)
    return sol.u[end], sol.retcode
end

function _batched_implicit_endpoint(fn, alg, U, A)
    return only(
        Reactant.Ops.batch(
            (u, a) -> begin
                prob = ODEProblem(fn, u, (0.0, 0.5), a)
                sol = solve(prob, alg; abstol = 1.0e-8, reltol = 1.0e-6)
                return sol.u[end]
            end,
            [U, A],
            Int64[size(U, 1)],
        )
    )
end

@testset "Compiled implicit solvers ($(length(u0)) equations)" for (u0, A0) in (
        ([1.0], reshape([-2.0], 1, 1)),
        ([1.0, 0.5], [-50.0 1.0; 1.0 -2.0]),
    )
    fn_ad = ODEFunction(stiff_rhs!)
    fn_an = ODEFunction(stiff_rhs!; jac = stiff_jac!)

    @testset "$name ($jac_name)" for (name, alg) in (
                ("Rosenbrock23", Rosenbrock23()),
                ("Rodas5P", Rodas5P()),
                ("TRBDF2", TRBDF2()),
                ("KenCarp4", KenCarp4()),
            ),
            (jac_name, fn) in (
                ("AD", fn_ad),
                ("analytic", fn_an),
            )
        host_u, host_rc = _implicit_endpoint(fn, alg, u0, A0)
        @test host_rc == ReturnCode.Success
        compiled_u, compiled_rc = Reactant.@jit _implicit_endpoint(
            fn, alg, Reactant.to_rarray(u0), Reactant.to_rarray(A0)
        )
        @test compiled_rc == ReturnCode.Success
        @test Array(compiled_u) ≈ host_u rtol = 1.0e-4 atol = 1.0e-5
    end
end

@testset "Batched implicit solvers (Ops.batch)" begin
    U = [
        1.0 0.5
        0.8 0.3
        1.2 0.7
        0.6 0.9
    ]
    A = zeros(4, 2, 2)
    A[1, :, :] .= [-50.0 1.0; 1.0 -2.0]
    A[2, :, :] .= [-30.0 0.5; 1.0 -1.5]
    A[3, :, :] .= [-80.0 2.0; 1.0 -3.0]
    A[4, :, :] .= [-40.0 1.5; 1.0 -2.5]
    fn_ad = ODEFunction(stiff_rhs!)
    fn_an = ODEFunction(stiff_rhs!; jac = stiff_jac!)

    @testset "$name ($jac_name)" for (name, alg) in (
                ("Rosenbrock23", Rosenbrock23()),
                ("Rodas5P", Rodas5P()),
                ("TRBDF2", TRBDF2()),
            ),
            (jac_name, fn) in (
                ("AD", fn_ad),
                ("analytic", fn_an),
            )
        expected = similar(U)
        for i in axes(U, 1)
            host_u, host_rc = _implicit_endpoint(fn, alg, U[i, :], A[i, :, :])
            @test host_rc == ReturnCode.Success
            expected[i, :] .= host_u
        end
        res = Reactant.@jit _batched_implicit_endpoint(
            fn, alg, Reactant.to_rarray(U), Reactant.to_rarray(A)
        )
        @test size(res) == size(U)
        @test Array(res) ≈ expected rtol = 1.0e-4 atol = 1.0e-5
    end
end

function nonauton_nonlinear_rhs!(du, u, A, t)
    du .= A * u .- 0.1 .* (u .^ 2) .+ sin(t)
    return nothing
end

function nonauton_nonlinear_endpoint(alg, u, A)
    prob = ODEProblem(nonauton_nonlinear_rhs!, u, (0.0, 0.5), A)
    sol = solve(prob, alg; abstol = 1.0e-8, reltol = 1.0e-6)
    return sol.u[end], sol.retcode
end

@testset "Out-of-place implicit rejection" begin
    oop_rhs(u, A, t) = A * u
    u0 = [1.0, 0.5]
    A0 = [-50.0 1.0; 1.0 -2.0]
    for alg in (Rosenbrock23(), TRBDF2())
        fn_oop = (u, A) -> solve(ODEProblem(oop_rhs, u, (0.0, 0.5), A), alg).u[end]
        @test_throws ArgumentError Reactant.@jit fn_oop(
            Reactant.to_rarray(u0), Reactant.to_rarray(A0)
        )
    end
end

@testset "Non-autonomous nonlinear implicit solvers" for (name, alg) in (
        ("Rosenbrock23", Rosenbrock23()),
        ("TRBDF2", TRBDF2()),
    )
    u0 = [1.0, 0.5]
    A0 = [-50.0 1.0; 1.0 -2.0]
    host_u, host_rc = nonauton_nonlinear_endpoint(alg, u0, A0)
    @test host_rc == ReturnCode.Success
    compiled_u, compiled_rc = Reactant.@jit nonauton_nonlinear_endpoint(
        alg, Reactant.to_rarray(u0), Reactant.to_rarray(A0)
    )
    @test compiled_rc == ReturnCode.Success
    @test Array(compiled_u) ≈ host_u rtol = 1.0e-4 atol = 1.0e-5
end

@testset "Compiled implicit executable reuse" begin
    u1 = [1.0, 0.5]
    A1 = [-50.0 1.0; 1.0 -2.0]
    u2 = [0.7, 1.3]
    A2 = [-30.0 0.5; 1.0 -3.0]
    fn_an = ODEFunction(stiff_rhs!; jac = stiff_jac!)
    compiled = Reactant.compile(
        (u, A) -> first(_implicit_endpoint(fn_an, Rosenbrock23(), u, A)),
        (Reactant.to_rarray(u1), Reactant.to_rarray(A1)),
    )
    for (u, A) in ((u1, A1), (u2, A2))
        host_u, host_rc = _implicit_endpoint(fn_an, Rosenbrock23(), u, A)
        @test host_rc == ReturnCode.Success
        res = compiled(Reactant.to_rarray(u), Reactant.to_rarray(A))
        @test Array(res) ≈ host_u rtol = 1.0e-4 atol = 1.0e-5
    end
end
