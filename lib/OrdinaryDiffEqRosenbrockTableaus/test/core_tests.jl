using OrdinaryDiffEqRosenbrockTableaus
using OrdinaryDiffEqRosenbrock: RodasTableau
using Test

const RT = OrdinaryDiffEqRosenbrockTableaus

@testset "OrdinaryDiffEqRosenbrockTableaus" begin
    @testset "Tableau construction" begin
        tab = RT.Rodas4Tableau(Float64, Float64)
        @test tab isa RodasTableau
        @test tab.gamma isa Float64

        tab = RT.Rodas42Tableau(Float64, Float64)
        @test tab isa RodasTableau

        tab = RT.Rodas4PTableau(Float64, Float64)
        @test tab isa RodasTableau

        tab = RT.Rodas4P2Tableau(Float64, Float64)
        @test tab isa RodasTableau

        tab = RT.Rodas5Tableau(Float64, Float64)
        @test tab isa RodasTableau

        tab = RT.ROS3PRodasTableau(Float64, Float64)
        @test tab isa RodasTableau

        tab = RT.Rodas3RodasTableau(Float64, Float64)
        @test tab isa RodasTableau

        tab = RT.Rodas3PRodasTableau(Float64, Float64)
        @test tab isa RodasTableau

        tab = RT.RosShamp4RodasTableau(Float64, Float64)
        @test tab isa RodasTableau

        tab = RT.ROS34PW2RodasTableau(Float64, Float64)
        @test tab isa RodasTableau

        tab = RT.RosenbrockW6S4OSRodasTableau(Float64, Float64)
        @test tab isa RodasTableau
    end

    @testset "BigFloat construction" begin
        tab = RT.Rodas4Tableau(BigFloat, BigFloat)
        @test tab.gamma isa BigFloat
        @test eltype(tab.A) == BigFloat
    end
end

if isempty(VERSION.prerelease)
    using Enzyme: Active, Const, Duplicated, EnzymeRules, Reverse,
        autodiff, guess_activity, make_zero, set_runtime_activity
    using OrdinaryDiffEqRosenbrock: ODEFunction, ODEProblem, Rodas5, SciMLBase, solve

    @testset "Enzyme inactive_type for RodasTableau" begin
        for tab in (
                RT.Rodas5Tableau(Float64, Float32),
                RT.Rodas4Tableau(Float64, Float64),
                RT.Rodas4Tableau(BigFloat, BigFloat),
            )
            @test EnzymeRules.inactive_type(typeof(tab))
            @test guess_activity(typeof(tab), Reverse) === Const{typeof(tab)}
        end

        rhs(u, p, t) = -p[1] .* u
        tgrad(u, p, t) = zero(u)
        p = Float32[0.7]
        ts = range(0.0f0, 1.5f0; length = 30)
        prob = ODEProblem(
            ODEFunction{false}(rhs; tgrad), [2.0, 0.0], (first(ts), last(ts)), p
        )
        sol = solve(prob, Rodas5(); saveat = ts, reltol = 1.0e-7, abstol = 1.0e-9)
        @test SciMLBase.successful_retcode(sol)
        @test guess_activity(typeof(sol), Reverse) === Duplicated{typeof(sol)}

        loss(s) = sum(abs2, Array(deepcopy(s)))
        dsol = make_zero(sol)
        autodiff(set_runtime_activity(Reverse), loss, Active, Duplicated(sol, dsol))
        @test first.(dsol.u) ≈ [4 * exp(-only(p) * Float64(t)) for t in ts] rtol = 1.0e-6
        @test all(iszero ∘ last, dsol.u)
    end
end

@time @testset "ODE Rosenbrock Convergence Tests" begin
    include("ode_rosenbrock_tests.jl")
end
