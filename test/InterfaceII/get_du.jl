using OrdinaryDiffEq, OrdinaryDiffEqCore, Test
using OrdinaryDiffEqBDF, OrdinaryDiffEqRosenbrock, OrdinaryDiffEqSDIRK
function lorenz!(du, u, p, t)
    du[1] = 10.0(u[2] - u[1])
    du[2] = u[1] * (28.0 - u[3]) - u[2]
    du[3] = u[1] * u[2] - (8 / 3) * u[3]
    return
end
u0 = [1.0; 0.0; 0.0]
tspan = (0.0, 3.0)
condition(u, t, integrator) = t == 0.2
cache = zeros(3)
affect!(integrator) = cache .= get_du(integrator)
dusave = DiscreteCallback(condition, affect!)
affect2!(integrator) = get_du!(cache, integrator)
dusave_inplace = DiscreteCallback(condition, affect2!)

prob = ODEProblem(lorenz!, u0, tspan)
sol = solve(
    prob, Tsit5(), tstops = [0.2], callback = dusave, abstol = 1.0e-12, reltol = 1.0e-12
)
res = copy(cache)

for alg in [
        Vern6(), Vern7(), Vern8(), Vern9(), Rodas4(), Rodas4P(),
        Rodas5(), Rodas5P(), TRBDF2(), KenCarp4(), FBDF(), QNDF(),
        # A CompositeAlgorithm must report the derivative of whichever
        # sub-algorithm is currently active, not of the wrapper.
        AutoTsit5(Rosenbrock23()), AutoTsit5(Rodas5P()),
        AutoVern7(Rodas4()), AutoVern9(Rodas4()), AutoVern9(Rodas5P()),
    ]
    sol = solve(
        prob, alg, tstops = [0.2], callback = dusave, abstol = 1.0e-12, reltol = 1.0e-12
    )
    @test res ≈ cache rtol = 1.0e-5

    sol = solve(
        prob, alg, tstops = [0.2], callback = dusave_inplace,
        abstol = 1.0e-12, reltol = 1.0e-12
    )
    @test res ≈ cache rtol = 1.0e-5
end

@testset "Tsit5 get_du! into a view at a continuous event" begin
    function rhs!(du::Vector{Float64}, u, p, t)
        du[1] = t
        du[2] = 0
        return nothing
    end

    @testset "$specialize" for specialize in (SciMLBase.AutoSpecialize, SciMLBase.FullSpecialize)
        storage = [1.0, NaN, NaN, 2.0]
        du = view(storage, 2:3)
        function affect!(integrator)
            get_du!(du, integrator)
            @test du ≈ [0.5, 0.0]
            @test (first(storage), last(storage)) == (1.0, 2.0)
            integrator.u[2] = du[1]
            return nothing
        end
        callback = ContinuousCallback((u, t, integrator) -> t - 0.5, affect!)
        f = ODEFunction{true, specialize}(rhs!)
        prob = ODEProblem(f, zeros(2), (0.0, 1.0))
        sol = solve(prob, Tsit5(); dt = 1.0, adaptive = false, callback)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end][2] ≈ 0.5
    end
end

struct GetDuWrappedVec <: AbstractVector{Float64}
    data::Vector{Float64}
end
Base.size(v::GetDuWrappedVec) = size(v.data)
Base.getindex(v::GetDuWrappedVec, i::Int) = v.data[i]
Base.setindex!(v::GetDuWrappedVec, val, i::Int) = (v.data[i] = val)
Base.copy(v::GetDuWrappedVec) = GetDuWrappedVec(copy(v.data))
Base.zero(v::GetDuWrappedVec) = GetDuWrappedVec(zeros(length(v.data)))
Base.IndexStyle(::Type{GetDuWrappedVec}) = IndexLinear()

@testset "Tsit5 get_du! with wrapper-preserving state at a continuous event" begin
    function rhs!(du::GetDuWrappedVec, u, p, t)
        du[1] = t
        du[2] = 0
        return nothing
    end

    @testset "$specialize" for specialize in (SciMLBase.AutoSpecialize, SciMLBase.FullSpecialize)
        @testset "tstops = $tstops" for tstops in (Float64[], [0.5])
            out_wrap = GetDuWrappedVec(zeros(2))
            storage = [1.0, NaN, NaN, 2.0]
            out_view = view(storage, 2:3)
            out_vec = zeros(2)
            function affect!(integrator)
                @test get_du(integrator) ≈ [0.5, 0.0]
                get_du!(out_wrap, integrator)
                @test out_wrap ≈ [0.5, 0.0]
                get_du!(out_view, integrator)
                @test out_view ≈ [0.5, 0.0]
                @test (first(storage), last(storage)) == (1.0, 2.0)
                get_du!(out_vec, integrator)
                @test out_vec ≈ [0.5, 0.0]
                integrator.u[2] = out_wrap[1]
                return nothing
            end
            callback = ContinuousCallback((u, t, integrator) -> t - 0.5, affect!)
            f = ODEFunction{true, specialize}(rhs!)
            prob = ODEProblem(f, GetDuWrappedVec(zeros(2)), (0.0, 1.0))
            sol = solve(prob, Tsit5(); dt = 1.0, adaptive = false, callback, tstops)
            @test SciMLBase.successful_retcode(sol)
            @test sol.u[end][2] ≈ 0.5
        end
    end
end

@testset "get_du! does not corrupt caller-owned parameter buffer at a continuous event" begin
    function cross!(du, u, p, t)
        du[1] = p[2]
        du[2] = p[1]
        return nothing
    end
    @testset "$alg_name / $specialize" for (alg_name, alg) in (
            ("Tsit5", Tsit5()),
            ("ROCK2", ROCK2()),
        ),
        specialize in (SciMLBase.AutoSpecialize, SciMLBase.FullSpecialize)
        p = [1.0, 2.0]
        function affect!(integrator)
            get_du!(integrator.p, integrator)
            return nothing
        end
        callback = ContinuousCallback((u, t, integrator) -> t - 0.5, affect!)
        f = ODEFunction{true, specialize}(cross!)
        prob = ODEProblem(f, zeros(2), (0.0, 1.0), p)
        sol = solve(prob, alg; dt = 1.0, adaptive = false, callback)
        @test SciMLBase.successful_retcode(sol)
        @test p == [2.0, 1.0]
        @test sol.u[end] ≈ [1.5, 1.5]
    end
end
