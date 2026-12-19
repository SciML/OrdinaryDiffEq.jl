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

@testset "Compiled implicit solvers" begin
    u0 = [1.0, 0.5]
    A0 = [-50.0 1.0; 1.0 -2.0]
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
