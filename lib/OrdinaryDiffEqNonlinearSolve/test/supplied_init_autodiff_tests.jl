using OrdinaryDiffEqNonlinearSolve, OrdinaryDiffEqRosenbrock
using NonlinearSolve, SCCNonlinearSolve
using SciMLBase
using SciMLBase: HomotopyProblem, OverrideInitData, SCCNonlinearProblem
using ForwardDiff
using Test

const saw_dual = Ref(false)

# Broyden and Klement, which do not differentiate, fail on this from x = 1.01, so the
# default polyalgorithm has to build a Jacobian.
function spike!(r, u, p)
    saw_dual[] |= eltype(u) <: ForwardDiff.Dual
    r[1] = 0.5 - exp(-1.0e4 * (u[1] - 1)^2)
    return nothing
end
function homotopy!(r, u, p, λ)
    saw_dual[] |= eltype(u) <: ForwardDiff.Dual
    r[1] = u[1]^2 - 1 - 3λ
    return nothing
end

const spike_root = 1 + sqrt(log(2)) / 100
spike_problem() = NonlinearProblem(spike!, [1.01])

cases = [
    (
        "SCCNonlinearProblem",
        SCCNonlinearProblem(
            (spike_problem(), spike_problem()),
            SciMLBase.Void{Any}.((Returns(nothing), Returns(nothing)))
        ),
        [spike_root, spike_root],
    ),
    (
        "NonlinearLeastSquaresProblem",
        NonlinearLeastSquaresProblem(
            NonlinearFunction(spike!; resid_prototype = zeros(1)), [1.01]
        ),
        [spike_root],
    ),
    ("HomotopyProblem", HomotopyProblem(homotopy!, [1.01]), [2.0]),
]

@testset "ForwardDiff through supplied initialization problems" begin
    @testset "$name, ODE iip = $iip" for (name, initprob, root) in
            cases, iip in (true, false)

        saw_dual[] = false
        data = OverrideInitData(initprob, nothing, sol -> collect(sol.u), nothing)
        rhs = iip ? ((du, u, p, t) -> (du .= u .- 1; nothing)) : ((u, p, t) -> u .- 1)
        n = length(root)
        f = ODEFunction{iip}(rhs; mass_matrix = zeros(n, n), initialization_data = data)
        prob = ODEProblem(f, fill(1.01, n), (0.0, 0.01))
        integ = init(prob, Rodas5P(); abstol = 1.0e-10, reltol = 1.0e-10)
        @test saw_dual[]
        @test integ.sol.retcode != SciMLBase.ReturnCode.InitialFailure
        @test integ.u ≈ root atol = 1.0e-8
    end
end
