using OrdinaryDiffEqRosenbrock, SciMLBase, Test
using OrdinaryDiffEqCore: OrdinaryDiffEqInterpolation

struct WrappedRosenbrockInterpolation{Cache, I <: OrdinaryDiffEqInterpolation{Cache}} <:
    OrdinaryDiffEqInterpolation{Cache}
    interp::I
    dense::Bool
end

WrappedRosenbrockInterpolation(interp::OrdinaryDiffEqInterpolation{Cache}) where {Cache} =
    WrappedRosenbrockInterpolation{Cache, typeof(interp)}(interp, interp.dense)

(wrapper::WrappedRosenbrockInterpolation)(args...) = wrapper.interp(args...)

function rosenbrock_interp_summary(alg; inplace = false)
    if inplace
        prob = ODEProblem{true}((du, u, p, t) -> (du .= -u), [1.0], (0.0, 1.0))
    else
        prob = ODEProblem{false}((u, p, t) -> -u, 1.0, (0.0, 1.0))
    end
    sol = solve(prob, alg; dt = 0.1, adaptive = false)
    return SciMLBase.interp_summary(sol)
end

@testset "Rosenbrock interpolation summaries" begin
    second_order = (ROS2(), ROS2PR(), ROS2S(), Rodas23W())
    third_order = (
        Rodas3(), Rodas3d(), Rodas3P(), ROS3P(), ROS3(), ROS3PR(), ROS3PRL(), ROS3PRL2(),
        Scholz4_7(), ROS34PW1a(), ROS34PW1b(), ROS34PW2(), ROS34PW3(), ROS34PRw(),
        ROK4a(), RosShamp4(), Veldd4(), Velds4(), GRK4A(), GRK4T(), Ros4LStab(),
        RosenbrockW6S4OS(), Rodas4(), Rodas42(), Rodas4P(), Rodas4P2(), Rodas4PW(),
    )
    fourth_order = (Rodas5(), Rodas5P(), Rodas5Pe(), Rodas5Pr())

    for alg in second_order
        @test occursin("2nd order", rosenbrock_interp_summary(alg))
    end
    for alg in third_order
        @test occursin("3rd order", rosenbrock_interp_summary(alg))
    end
    for alg in fourth_order
        @test occursin("4th order", rosenbrock_interp_summary(alg))
    end
    @test occursin("5th order", rosenbrock_interp_summary(Rodas6P()))

    @test rosenbrock_interp_summary(ROS2()) == "2nd order Hermite"
    @test rosenbrock_interp_summary(ROS34PW3()) == "3rd order Hermite"
    @test rosenbrock_interp_summary(Rodas4()) ==
        "specialized 3rd order \"free\" stiffness-aware interpolation"
    @test rosenbrock_interp_summary(Rodas5P()) ==
        "specialized 4th order \"free\" stiffness-aware interpolation"
    @test rosenbrock_interp_summary(Rodas6P()) ==
        "specialized 5th order \"free\" stiffness-aware interpolation"

    for alg in (ROS34PW3(), Rodas5P())
        @test rosenbrock_interp_summary(alg; inplace = true) == rosenbrock_interp_summary(alg)
    end

    prob = ODEProblem{false}((u, p, t) -> -u, 1.0, (0.0, 1.0))
    sol = solve(prob, Rodas5P(); dt = 0.1, adaptive = false, dense = false)
    @test SciMLBase.interp_summary(sol) == "1st order linear"
end

@testset "Rosenbrock interpolation wrapper fallback" begin
    prob = ODEProblem{false}((u, p, t) -> -u, 1.0, (0.0, 1.0))
    for dense in (true, false)
        sol = solve(prob, Rodas6P(); dt = 0.1, adaptive = false, dense)
        wrapper = WrappedRosenbrockInterpolation(sol.interp)
        @test SciMLBase.interp_summary(wrapper) ==
            SciMLBase.interp_summary(typeof(sol.interp.cache), dense)
        @test wrapper(0.05, nothing, Val{0}, prob.p) == sol(0.05)
    end
end
