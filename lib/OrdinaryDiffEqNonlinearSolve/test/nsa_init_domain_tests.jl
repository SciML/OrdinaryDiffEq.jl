using OrdinaryDiffEqBDF, OrdinaryDiffEqSDIRK
using OrdinaryDiffEqNonlinearSolve
using OrdinaryDiffEqNonlinearSolve: HomotopyNonlinearSolveAlg, NLNewton, NonlinearSolveAlg
using NonlinearSolve: DFSane, LevenbergMarquardt, NewtonRaphson, TrustRegion
using LineSearch: RobustNonMonotoneLineSearch
using ADTypes, LinearAlgebra, NonlinearSolveBase, SciMLBase, SciMLOperators, SparseArrays, StaticArrays
using OrdinaryDiffEqCore: CompositeAlgorithm, Predictor
import ForwardDiff
using Test

# These are defined only near their solutions, not at a zero state, at twice the initial state
# or at `t = 0`.
f(u, p, t) = map(u -> -sqrt(u - 1) * sqrt(3 - u) * sqrt(t - 1), u)
f!(du, u, p, t) = (du .= f(u, p, t); nothing)
g(du, u, p, t) = du - f(u, p, t)
g!(r, du, u, p, t) = (r .= g(du, u, p, t); nothing)

const TSPAN = (2.0, 2.1)

function same_solution(prob, alg, nlsolve)
    ref = solve(prob, alg(nlsolve = NLNewton()); reltol = 1.0e-8, abstol = 1.0e-8)
    sol = solve(prob, alg(; nlsolve); reltol = 1.0e-8, abstol = 1.0e-8)
    @test SciMLBase.successful_retcode(ref)
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end] ≈ ref.u[end] rtol = 1.0e-5
    return nothing
end

@testset "$name, $(nameof(alg)), $solver" for (name, prob) in (
            ("in place", ODEProblem(f!, [2.0], TSPAN)),
            ("out of place", ODEProblem(f, [2.0], TSPAN)),
            ("SVector", ODEProblem(f, SVector(2.0), TSPAN)),
            ("scalar", ODEProblem(f, 2.0, TSPAN)),
        ),
        alg in (ImplicitEuler, TRBDF2, KenCarp4, FBDF),
        (solver, nlsolve) in (
            ("default", NonlinearSolveAlg()),
            ("TrustRegion", NonlinearSolveAlg(TrustRegion())),
        )

    same_solution(prob, alg, nlsolve)
end

@testset "homotopy, $name" for (name, prob) in (
        ("in place", ODEProblem(f!, [2.0], TSPAN)),
        ("out of place", ODEProblem(f, [2.0], TSPAN)),
    )
    same_solution(prob, ImplicitEuler, HomotopyNonlinearSolveAlg())
end

@testset "DAE, $name, $(nameof(alg))" for (name, prob) in (
            ("in place", DAEProblem(g!, [-1.0], [2.0], TSPAN; differential_vars = [true])),
            ("out of place", DAEProblem(g, [-1.0], [2.0], TSPAN; differential_vars = [true])),
        ), alg in (DImplicitEuler, DABDF2, DFBDF, DNordsieckBDF)

    same_solution(prob, alg, NonlinearSolveAlg())
end

@testset "DAE that returns a view, $(nameof(alg))" for alg in (DImplicitEuler, DABDF2, DFBDF, DNordsieckBDF)
    r(du, u, p, t) = view([-0.5u[1] - du[1], u[1] - u[2]], 1:2)
    prob = DAEProblem{false}(r, [-0.5, -0.5], [1.0, 1.0], (0.0, 1.0); differential_vars = [true, false])
    same_solution(prob, alg, NonlinearSolveAlg())
end

# The residual restricts the derivative, which starts at 3 and is never zero.
@testset "DAE that needs du > t - 1, $(iip ? "in" : "out of") place" for iip in (true, false)
    r(du, u, p, t) = [sqrt(du[1] + 1 - t) - sqrt(2.0)]
    r(out, du, u, p, t) = (out .= r(du, u, p, t); nothing)
    prob = DAEProblem{iip}(r, [3.0], [1.0], (2.0, 2.1); differential_vars = [true])
    sol = solve(
        prob, DNordsieckBDF(nlsolve = NonlinearSolveAlg());
        dt = 0.01, reltol = 1.0e-8, abstol = 1.0e-8
    )
    @test SciMLBase.successful_retcode(sol)
    @test sol.t[end] == 2.1
    @test sol.u[end][1] ≈ 1.305 atol = 1.0e-6
end

# The state starts on the edge of the domain, which a finite difference at `t = 0` leaves.
@testset "ODE at the edge of its domain, $predictor" for predictor in
    (Predictor.Linear, Predictor.Trivial)

    h(u, p, t) = [-1 - sqrt(t - 1 - u[1])^3]
    dt = 0.01
    sol = solve(
        ODEProblem(h, [-1.0], (0.0, 0.1)),
        ImplicitEuler(; nlsolve = NonlinearSolveAlg(), predictor); dt, adaptive = false
    )
    @test SciMLBase.successful_retcode(sol)
    @test sol.t[end] ≈ 0.1
    for n in 2:length(sol.t)
        @test abs((sol.u[n] - sol.u[n - 1] - dt * h(sol.u[n], nothing, sol.t[n]))[1]) < 1.0e-7
    end
end

# Everything a user's function is called with, without the derivative part of dual numbers.
const SEEN = Set{Any}()
plain(x) = ForwardDiff.value.(x)
see(name, args...) = (push!(SEEN, (name, map(plain, args)...)); nothing)
function seen(f)
    empty!(SEEN)
    f()
    return copy(SEEN)
end

rf(u, p, t) = (see(:f, u, p, t); -p .* u)
rf!(du, u, p, t) = (see(:f, u, p, t); du .= .-p .* u; nothing)
rjac(u, p, t) = (see(:jac, u, p, t); [-p 0; 0 -p])
rjac!(J, u, p, t) = (see(:jac, u, p, t); J .= [-p 0; 0 -p]; nothing)
rd(du, u, p, t) = (see(:f, du, u, p, t); du .+ p .* u)
rd!(r, du, u, p, t) = (see(:f, du, u, p, t); r .= du .+ p .* u; nothing)
operator_jac() = MatrixOperator(
    [-2.0 0; 0 -2.0]; update_func! = (J, u, p, t) -> rjac!(J, u, p, t)
)
rode(f, u0 = [1.0, 2.0]) = ODEProblem(f, u0, (1.0, 1.5), 2.0)
rdae(f) = DAEProblem(f, [-2.0, -4.0], [1.0, 2.0], (1.0, 1.5), 2.0; differential_vars = [true, true])

@testset "construction calls nothing NLNewton does not, $name, $(nameof(alg))" for (name, prob, algs) in (
            ("in place", rode(rf!), (TRBDF2, FBDF)),
            ("out of place", rode(rf), (TRBDF2, FBDF)),
            ("static", rode(rf, SVector(1.0, 2.0)), (TRBDF2, FBDF)),
            ("jac in place", rode(ODEFunction(rf!; jac = rjac!)), (TRBDF2, FBDF)),
            ("jac out of place", rode(ODEFunction(rf; jac = rjac)), (TRBDF2, FBDF)),
            ("operator jac", rode(ODEFunction(rf!; jac_prototype = operator_jac())), (TRBDF2, FBDF)),
            ("mass matrix", rode(ODEFunction(rf!; mass_matrix = Diagonal([1.0, 2.0]))), (TRBDF2, FBDF)),
            ("DAE in place", rdae(rd!), (DImplicitEuler, DABDF2, DFBDF, DNordsieckBDF)),
            ("DAE out of place", rdae(rd), (DImplicitEuler, DABDF2, DFBDF, DNordsieckBDF)),
        ), alg in algs, inner in (NewtonRaphson(), TrustRegion())

    build(nlsolve) = seen(() -> init(prob, alg(; nlsolve); dt = 0.01))
    @test issubset(build(NonlinearSolveAlg(inner)), build(NLNewton()))
end

# The same for a solver that a composite algorithm starts later, a resize before the first
# stage and a second solve on the same integrator.
@testset "user functions see only real points, $scenario" for scenario in
    (:composite, :resize, :reinit)

    f!(du, u, p, t) = (see(:f, u, p, t); du .= -u; nothing)
    prob = ODEProblem(f!, [1.0, 2.0], (1.0, 2.0), nothing)
    stiff = ImplicitEuler(nlsolve = NonlinearSolveAlg(NewtonRaphson()))
    alg = scenario === :composite ?
        CompositeAlgorithm(
            (ImplicitEuler(), stiff), integ -> integ.t > 1.45 ? 2 : 1
        ) : stiff
    points = seen() do
        integ = init(prob, alg; dt = 0.1, adaptive = false)
        if scenario === :resize
            resize!(integ, 3)
            integ.u .= [1.0, 2.0, 3.0]
            integ.uprev .= integ.u
        end
        solve!(integ)
        if scenario === :reinit
            reinit!(integ)
            solve!(integ)
        end
        @test SciMLBase.successful_retcode(integ.sol)
        @test integ.u ≈ (scenario === :resize ? [1, 2, 3] : [1, 2]) ./ 1.1^10
    end
    # The exact stages decay from the initial state. No call is at zero, or before the start.
    @test all(((_, u, _, t),) -> 1 <= t <= 2.0 + 1.0e-8 && all(>(0.3), u), points)
end

# The nonmonotone line search remembers the first residual. A zero one refuses every later step.
@testset "a placeholder leaves no history, $(iip ? "in" : "out of") place" for iip in (true, false)
    f(u, p, t) = @. -2 * u + 0.1 * u^2
    f(du, u, p, t) = (du .= f(u, p, t); nothing)
    prob = ODEProblem{iip}(f, [1.0, 2.0], (0.0, 1.0))
    ref, sol = map((NLNewton(), NonlinearSolveAlg(DFSane()))) do nlsolve
        solve(prob, ImplicitEuler(; nlsolve); dt = 0.1, adaptive = false)
    end
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end] ≈ ref.u[end] rtol = 1.0e-3
end

@testset "out-of-place f returning another array type rebuilds safely" begin
    for (u0, f) in (
                ([1.0, 0.0], (u, p, t) -> -SVector{2}(u)),
                ([1.0, 0.0], (u, p, t) -> MVector(-u[1], -u[2])),
                (MVector(1.0, 0.0), (u, p, t) -> SVector(u[2], -u[1])),
            ),
            (inner, check_mvec) in (
                (DFSane(), true),
                (NewtonRaphson(linesearch = RobustNonMonotoneLineSearch()), false),
            )

        prob = ODEProblem{false}(f, u0, (0.0, 0.1))
        sol = solve(
            prob, ImplicitEuler(nlsolve = NonlinearSolveAlg(inner));
            dt = 0.01, adaptive = false
        )
        if u0 isa Vector
            @test SciMLBase.successful_retcode(sol)
            @test sol.u[end] ≈ [1.0, 0.0] ./ 1.01^10 rtol = 1.0e-3
        elseif check_mvec
            @test SciMLBase.successful_retcode(sol)
        else
            # On master this case returns ConvergenceFailure rather than throwing MethodError.
            @test sol isa SciMLBase.ODESolution
        end
    end
end

@testset "out-of-place view-valued DAE residual uses nonzero invγdt at init" begin
    r(du, u, p, t) = view([sqrt(du[1] - 1.0) - sqrt(2.0)], 1:1)
    prob = DAEProblem{false}(r, [3.0], [2.0], (0.0, 0.1); differential_vars = [true])
    sol = solve(
        prob, DNordsieckBDF(nlsolve = NonlinearSolveAlg());
        dt = 0.01, adaptive = false
    )
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end] ≈ [2.3] atol = 1.0e-10
end

@testset "DFSane continues after an exactly solved first stage" begin
    f(u, p, t) = 1 .- u .- 64t * (t - 0.125)
    f(du, u, p, t) = (du .= f(u, p, t); nothing)
    for iip in (true, false)
        prob = ODEProblem{iip}(f, [1.0], (0.0, 0.25))
        sol = solve(
            prob, ImplicitEuler(nlsolve = NonlinearSolveAlg(DFSane()));
            dt = 0.125, adaptive = false
        )
        @test sol.retcode == SciMLBase.ReturnCode.Success
        @test sol.u[end] ≈ [7 / 9] atol = 1.0e-6
    end
end

@testset "OOP placeholder does not apply mass matrix before update_coefficients!" begin
    struct GuardedMass{T} <: AbstractMatrix{T}
        ready::Base.RefValue{Bool}
    end
    Base.size(::GuardedMass) = (1, 1)
    Base.getindex(::GuardedMass, i::Int, j::Int) = 0.25
    OrdinaryDiffEqNonlinearSolve.ArrayInterface.issingular(::GuardedMass) = false
    SciMLOperators.update_coefficients!(m::GuardedMass, u, p, t) =
        (m.ready[] = true; nothing)
    Base.:*(m::GuardedMass, u::Vector) =
        m.ready[] ? 0.25u : error("mass applied before update_coefficients!")
    Base.:*(::GuardedMass{Real}, s::Number) = reshape([0.25s], 1, 1)

    for T in (Float64, Real)
        f_gm = ODEFunction{false}((u, p, t) -> -u; mass_matrix = GuardedMass{T}(Ref(false)))
        sol_gm = solve(
            ODEProblem(f_gm, [1.0], (0.0, 0.2)),
            ImplicitEuler(nlsolve = NonlinearSolveAlg());
            dt = 0.1, adaptive = false, initializealg = SciMLBase.NoInit(),
        )
        @test sol_gm.retcode == SciMLBase.ReturnCode.Success
        @test sol_gm.t[end] == 0.2
        @test sol_gm.u[end] ≈ [0.510204081632653]
    end
end

using SparseConnectivityTracer: TracerLocalSparsityDetector, TracerSparsityDetector

struct DetectedSparseNewton <:
    OrdinaryDiffEqNonlinearSolve.NonlinearSolveBase.AbstractNonlinearSolveAlgorithm end
function SciMLBase.__init(prob::NonlinearProblem, ::DetectedSparseNewton; kwargs...)
    residual = prob.f
    f_sp = NonlinearFunction{false}(
        (u, p) -> residual(u, p); sparsity = TracerSparsityDetector()
    )
    return init(
        NonlinearProblem(f_sp, prob.u0, prob.p),
        NewtonRaphson(autodiff = OrdinaryDiffEqNonlinearSolve.ADTypes.AutoForwardDiff());
        kwargs...,
    )
end

@testset "Mixed-precision Jacobian, sparsity tracer init, and rectangular DAE residual" begin
    h = ldexp(1.0f0, -126)
    prob_mp = ODEProblem((u, p, t) -> -ldexp(3.0, 126) .* u, [1.0f0], (0.0f0, h))
    alg_mp = ImplicitEuler(;
        predictor = Predictor.Trivial,
        nlsolve = NonlinearSolveAlg(
            NewtonRaphson(autodiff = OrdinaryDiffEqNonlinearSolve.ADTypes.AutoForwardDiff())
        ),
    )
    sol_mp = solve(prob_mp, alg_mp; dt = h, adaptive = false)
    @test sol_mp.retcode == SciMLBase.ReturnCode.Success
    @test sol_mp.u[end] ≈ Float32[0.25]

    A_sp = [-1.0 10.0; -10.0 -1.0]
    prob_sp = ODEProblem((u, p, t) -> A_sp * u, [1.0, 0.0], (0.0, 0.2))
    sol_sp = solve(
        prob_sp, ImplicitEuler(nlsolve = NonlinearSolveAlg(DetectedSparseNewton()));
        dt = 0.2, adaptive = false,
    )
    @test sol_sp.retcode == SciMLBase.ReturnCode.Success
    @test sol_sp.u[end] ≈ [0.2205882353, -0.3676470588] atol = 1.0e-8

    p_any = Ref{Any}(-ldexp(3.0, 126))
    prob_mp_any = ODEProblem((u, p, t) -> p_any[] .* u, Float32[1], (0.0f0, h))
    sol_mp_any = solve(prob_mp_any, alg_mp; dt = h, adaptive = false)
    @test sol_mp_any.retcode == SciMLBase.ReturnCode.Success
    @test sol_mp_any.u[end] ≈ Float32[0.25]

    for (label, g_rect) in (
            ("SVector", (du, u, p, t) -> SVector(du[1] + u[1], 2 * (du[1] + u[1]))),
            ("Vector", (du, u, p, t) -> [du[1] + u[1], 2 * (du[1] + u[1])]),
        )
        prob_rect = DAEProblem{false}(
            g_rect, [-1.0], [1.0], (0.0, 0.125); differential_vars = [true]
        )
        for ALG in (DImplicitEuler, DNordsieckBDF)
            sol_r = solve(
                prob_rect, ALG(nlsolve = NonlinearSolveAlg());
                dt = 0.125, adaptive = false, initializealg = SciMLBase.NoInit(),
            )
            @test sol_r.retcode == SciMLBase.ReturnCode.Success
            @test sol_r.u[end] ≈ [0.8888888888888888] atol = 1.0e-8
        end
    end
end


@testset "Complex-state real-residual DAE falls back cleanly at init" begin
    r_cplx(du, u, p, t) = [real(du[1] + u[1]), imag(du[1])]
    prob_cplx = DAEProblem{false}(
        r_cplx, ComplexF64[-1], ComplexF64[1 + 2im], (0.0, 0.25);
        differential_vars = [true]
    )
    sol_cplx = solve(
        prob_cplx, DImplicitEuler(nlsolve = NonlinearSolveAlg());
        dt = 0.125, adaptive = false, initializealg = SciMLBase.NoInit()
    )
    @test sol_cplx.retcode == SciMLBase.ReturnCode.Success
    @test sol_cplx.u[end] ≈ ComplexF64[0.7901234567901234 + 2im] atol = 1.0e-12
end


@testset "Mixed-precision OOP homotopy keeps RHS precision" begin
    prob_hmp = ODEProblem((u, p, t) -> -1.0e40 * u, Float32[1], (0.0f0, 0.125f0))
    alg_hmp = ImplicitEuler(nlsolve = HomotopyNonlinearSolveAlg(abstol = 1.125f0))
    sol_hmp = solve!(init(prob_hmp, alg_hmp; dt = 0.125f0, adaptive = false))
    @test sol_hmp.retcode == SciMLBase.ReturnCode.Success
    @test sol_hmp.t[end] == 0.125f0
end


@testset "Sparsity detection rebuilds against the real stage residual" begin
    struct _InitFiniteProbe <: ADTypes.AbstractSparsityDetector end
    function ADTypes.jacobian_sparsity(f, u, ::_InitFiniteProbe)
        y = f(u)
        S = falses(length(y), length(u))
        xp = copy(u)
        for j in eachindex(u)
            xp[j] += 1.0e-3
            S[:, j] .= f(xp) .!= y
            xp[j] = u[j]
        end
        return sparse(S)
    end
    struct _InitFiniteProbeIIP <: ADTypes.AbstractSparsityDetector end
    function ADTypes.jacobian_sparsity(f!, y, u, ::_InitFiniteProbeIIP)
        y0 = similar(y)
        f!(y0, u)
        S = falses(length(y), length(u))
        xp = copy(u)
        yp = similar(y)
        for j in eachindex(u)
            xp[j] += 1.0e-3
            f!(yp, xp)
            S[:, j] .= yp .!= y0
            xp[j] = u[j]
        end
        return sparse(S)
    end
    struct _InitDetectedNewton{D} <: NonlinearSolveBase.AbstractNonlinearSolveAlgorithm
        detector::D
    end
    function SciMLBase.__init(prob::NonlinearProblem, alg::_InitDetectedNewton; kwargs...)
        iip = SciMLBase.isinplace(prob)
        nf = NonlinearFunction{iip}(prob.f.f; sparsity = alg.detector)
        ad = iip ? ADTypes.AutoFiniteDiff() : ADTypes.AutoForwardDiff()
        return SciMLBase.__init(
            NonlinearProblem(nf, prob.u0, prob.p),
            NewtonRaphson(autodiff = ad); kwargs...
        )
    end

    A = [-1.0 10.0; -10.0 -1.0]
    ref_u = [0.22058823529411764, -0.36764705882352944]
    prob_oop = ODEProblem((u, p, t) -> p * u, [1.0, 0.0], (0.0, 0.2), A)
    sol_oop = solve(
        prob_oop, ImplicitEuler(nlsolve = NonlinearSolveAlg(_InitDetectedNewton(_InitFiniteProbe())));
        dt = 0.2, adaptive = false
    )
    @test sol_oop.retcode == SciMLBase.ReturnCode.Success
    @test sol_oop.u[end] ≈ ref_u

    prob_iip = ODEProblem((du, u, p, t) -> (du .= p * u; nothing), [1.0, 0.0], (0.0, 0.2), A)
    sol_iip = solve(
        prob_iip, ImplicitEuler(nlsolve = NonlinearSolveAlg(_InitDetectedNewton(_InitFiniteProbeIIP())));
        dt = 0.2, adaptive = false
    )
    @test sol_iip.retcode == SciMLBase.ReturnCode.Success
    @test sol_iip.u[end] ≈ ref_u

    poly = NonlinearSolveBase.NonlinearSolvePolyAlgorithm(
        (_InitDetectedNewton(_InitFiniteProbe()), _InitDetectedNewton(_InitFiniteProbe()))
    )
    sol_poly = solve(
        prob_oop, ImplicitEuler(nlsolve = NonlinearSolveAlg(poly));
        dt = 0.2, adaptive = false
    )
    @test sol_poly.retcode == SciMLBase.ReturnCode.Success
    @test sol_poly.u[end] ≈ ref_u
end

@testset "OOP fallback preserves first-stage Jacobian stats" begin
    calls = Ref(0)
    f_uninf(u, p, t) = (calls[] += 1; Base.inferencebarrier(-u))
    prob_uninf = ODEProblem(f_uninf, [1.0], (0.0, 0.125))
    alg_uninf = ImplicitEuler(
        nlsolve = NonlinearSolveAlg(NewtonRaphson(autodiff = ADTypes.AutoFiniteDiff()))
    )
    sol_uninf = solve(prob_uninf, alg_uninf; dt = 0.125, adaptive = false)
    @test sol_uninf.retcode == SciMLBase.ReturnCode.Success
    @test sol_uninf.stats.njacs >= 1
end

@testset "Underdetermined OOP DAE with LevenbergMarquardt rebuilds cleanly" begin
    r(du, u, p, t) = [du[1] + u[1]]
    prob = DAEProblem{false}(
        r, [-1.0, 0.0], [1.0, 2.0], (0.0, 0.125); differential_vars = [true, false]
    )
    sol = solve(
        prob, DImplicitEuler(nlsolve = NonlinearSolveAlg(LevenbergMarquardt()));
        dt = 0.125, adaptive = false, initializealg = SciMLBase.NoInit()
    )
    @test sol.retcode == SciMLBase.ReturnCode.Success
    @test sol.u[end] ≈ [0.8888894938056526, 2.0] rtol = 1.0e-4
end

@testset "Rectangular IIP DAE placeholder uses declared residual length" begin
    struct _RectDAEInner <: NonlinearSolveBase.AbstractNonlinearSolveAlgorithm end
    function SciMLBase.__init(p::NonlinearProblem, ::_RectDAEInner; kwargs...)
        f = NonlinearFunction{true}(p.f.f; resid_prototype = zeros(1))
        return SciMLBase.__init(NonlinearProblem(f, p.u0, p.p), NewtonRaphson(); kwargs...)
    end
    r!(out, du, u, p, t) = (out[1] = du[1] + u[1]; nothing)
    prob = DAEProblem(
        r!, [-1.0, 0.0], [1.0, 2.0], (0.0, 0.125); differential_vars = [true, false]
    )
    sol = solve(
        prob, DImplicitEuler(nlsolve = NonlinearSolveAlg(_RectDAEInner()));
        dt = 0.125, adaptive = false, initializealg = SciMLBase.NoInit()
    )
    @test sol.retcode == SciMLBase.ReturnCode.Success
    @test sol.u[end] ≈ [0.8888888888888888, 2.0]
end

@testset "One-step OOP DAE reports real-stage Jacobian stats" begin
    times = Float64[]
    function r(du, u, p, t)
        eltype(du) <: ForwardDiff.Dual && push!(times, t)
        return du + u
    end
    prob = DAEProblem{false}(r, [-1.0], [1.0], (1.0, 1.125); differential_vars = [true])
    sol = solve(
        prob,
        DImplicitEuler(
            nlsolve = NonlinearSolveAlg(NewtonRaphson(autodiff = ADTypes.AutoForwardDiff()))
        );
        dt = 0.125, adaptive = false, initializealg = SciMLBase.NoInit()
    )
    @test sol.retcode == SciMLBase.ReturnCode.Success
    @test sol.stats.njacs >= 1
    @test all(==(1.125), times)
end

@testset "Rectangular OOP DAE with declared sparsity skips init clash" begin
    struct _WithSparsity{S} <: NonlinearSolveBase.AbstractNonlinearSolveAlgorithm
        sparsity::S
    end
    function SciMLBase.__init(p::NonlinearProblem, a::_WithSparsity; kw...)
        f = NonlinearFunction{false}(p.f.f; sparsity = a.sparsity)
        return SciMLBase.__init(
            NonlinearProblem(f, p.u0, p.p),
            NewtonRaphson(autodiff = ADTypes.AutoFiniteDiff()); kw...
        )
    end
    calls = Ref(0)
    function r(du, u, p, t)
        calls[] += 1
        return [du[1] + u[1], du[2] + u[2], du[1] + du[2] + u[1] + u[2]]
    end
    prob = DAEProblem{false}(
        r, [-1.0, -2.0], [1.0, 2.0], (0.0, 0.125); differential_vars = [true, true]
    )
    inner = _WithSparsity(sparse(Bool[1 0; 0 1; 1 1]))
    integ = init(
        prob, DImplicitEuler(nlsolve = NonlinearSolveAlg(inner));
        dt = 0.125, adaptive = false, initializealg = SciMLBase.NoInit()
    )
    @test calls[] == 0
    sol = solve!(integ)
    @test sol.retcode == SciMLBase.ReturnCode.Success
    @test sol.u[end] ≈ [0.8888888888888888, 1.7777777777777777]
end

@testset "Local sparsity tracing keeps init pattern across stages" begin
    struct _WithLocalSparsity{S} <: NonlinearSolveBase.AbstractNonlinearSolveAlgorithm
        sparsity::S
    end
    function SciMLBase.__init(p::NonlinearProblem, a::_WithLocalSparsity; kw...)
        f = NonlinearFunction{false}(p.f.f; sparsity = a.sparsity)
        return SciMLBase.__init(
            NonlinearProblem(f, p.u0, p.p),
            NewtonRaphson(autodiff = ADTypes.AutoFiniteDiff()); kw...
        )
    end
    f_switch(u, p, t) = [-u[1] + 800 * (t - 0.125) * u[2], -800 * (t - 0.125) * u[1] - u[2]]
    prob = ODEProblem(f_switch, [1.0, 2.0], (0.0, 0.25))
    inner = _WithLocalSparsity(TracerLocalSparsityDetector())
    sol = solve(prob, ImplicitEuler(nlsolve = NonlinearSolveAlg(inner)); dt = 0.125, adaptive = false)
    @test sol.retcode == SciMLBase.ReturnCode.Success
end

@testset "Static RHS with abstract element type falls back from placeholder" begin
    prob = ODEProblem((u, p, t) -> SVector{2, Any}(-u[1], -u[2]), [1.0, 2.0], (0.0, 0.125))
    ref = [0.8888888888888888, 1.7777777777777777]
    for nlalg in (
            NonlinearSolveAlg(NewtonRaphson(autodiff = ADTypes.AutoFiniteDiff())),
            HomotopyNonlinearSolveAlg(),
        )
        sol = solve(prob, ImplicitEuler(nlsolve = nlalg); dt = 0.125, adaptive = false)
        @test sol.retcode == SciMLBase.ReturnCode.Success
        @test sol.u[end] ≈ ref
    end
end

@testset "TRBDF2 with AutoSparse keeps error smoothing enabled" begin
    function f_sparse_trbdf2!(du, u, p, t)
        du[1] = -1.0e4 * (u[1] - cos(t)) - sin(t)
        du[2] = -u[2]
        return nothing
    end
    prob = ODEProblem(f_sparse_trbdf2!, [1.0, 1.0], (0.0, 4.0))
    ad = ADTypes.AutoSparse(
        ADTypes.AutoForwardDiff(); sparsity_detector = TracerSparsityDetector()
    )
    alg = TRBDF2(nlsolve = NonlinearSolveAlg(NewtonRaphson(autodiff = ad)))
    integ = init(prob, alg; reltol = 1.0e-6, abstol = 1.0e-7)
    @test OrdinaryDiffEqNonlinearSolve.can_smooth_est(integ.cache.nlsolver)
    step!(integ)
    @test OrdinaryDiffEqNonlinearSolve.can_smooth_est(integ.cache.nlsolver)
    sol = solve!(integ)
    @test sol.retcode == SciMLBase.ReturnCode.Success
    @test sol.stats.naccept < 80
end

@testset "Size-selected inner algorithm survives resize!" begin
    struct _SizeSelectedNewton <: NonlinearSolveBase.AbstractNonlinearSolveAlgorithm end
    function SciMLBase.__init(p::NonlinearProblem, ::_SizeSelectedNewton; kw...)
        return init(p, length(p.u0) == 1 ? NewtonRaphson() : TrustRegion(); kw...)
    end
    decay!(du, u, p, t) = (du .= -u; nothing)
    grow!(i) = (resize!(i, 2); i.u[2] = 1.0; nothing)
    cb = DiscreteCallback((u, t, i) -> t == 0.125, grow!)
    prob = ODEProblem(decay!, [1.0], (0.0, 0.25))
    sol = solve(
        prob, ImplicitEuler(nlsolve = NonlinearSolveAlg(_SizeSelectedNewton()));
        dt = 0.125, adaptive = false, tstops = [0.125], callback = cb
    )
    @test sol.retcode == SciMLBase.ReturnCode.Success
    @test sol.t[end] == 0.25
    @test sol.u[end] ≈ [0.7901234567901234, 0.8888888888888888]
end

@testset "OOP DAE local sparsity tracing observes t = 0" begin
    struct _DetectedDAENewton{D, A} <: NonlinearSolveBase.AbstractNonlinearSolveAlgorithm
        detector::D
        ad::A
    end
    function SciMLBase.__init(p::NonlinearProblem, a::_DetectedDAENewton; kw...)
        f = NonlinearFunction{false}(p.f.f; sparsity = a.detector)
        return init(NonlinearProblem(f, p.u0, p.p), NewtonRaphson(autodiff = a.ad); kw...)
    end
    r(du, u, p, t) = du + u + 80 * (t - 0.125) * [u[2], -u[1]]
    prob = DAEProblem{false}(
        r, [-1.0, -10.0], [1.0, 0.0], (0.0, 0.25); differential_vars = [true, true]
    )
    for ad in (ADTypes.AutoForwardDiff(), ADTypes.AutoFiniteDiff())
        inner = _DetectedDAENewton(TracerLocalSparsityDetector(), ad)
        sol = solve(
            prob, DImplicitEuler(nlsolve = NonlinearSolveAlg(inner));
            dt = 0.125, adaptive = false, initializealg = SciMLBase.NoInit()
        )
        @test sol.retcode == SciMLBase.ReturnCode.Success
        @test sol.t[end] == 0.25
        @test sol.u[end] ≈ [0.35359116022099446, 0.3928790669122161]
    end
end

@testset "Square OOP Vector DAE reuses init cache without phantom njacs" begin
    struct _CountJacDAE <: NonlinearSolveBase.AbstractNonlinearSolveAlgorithm
        calls::Base.RefValue{Int}
    end
    function SciMLBase.__init(p::NonlinearProblem, a::_CountJacDAE; kw...)
        jac(z, q) = (a.calls[] += 1; fill(q[2] * q[4] + 1, 1, 1))
        f = NonlinearFunction{false}(p.f.f; jac)
        return init(NonlinearProblem(f, p.u0, p.p), NewtonRaphson(); kw...)
    end
    calls = Ref(0)
    r(du, u, p, t) = du + u
    prob = DAEProblem{false}(r, [-1.0], [1.0], (0.0, 1.0); differential_vars = [true])
    integ = init(
        prob, DImplicitEuler(nlsolve = NonlinearSolveAlg(_CountJacDAE(calls)));
        dt = 0.125, adaptive = false, save_everystep = false, initializealg = SciMLBase.NoInit()
    )
    step!(integ)
    @test (integ.stats.njacs, calls[]) == (1, 1)
    step!(integ)
    @test (integ.stats.njacs, calls[]) == (2, 2)
end

@testset "HomotopySweep with TracerSparsityDetector keeps init-traced pattern" begin
    struct _HomotopySparseNewton{D} <: NonlinearSolveBase.AbstractNonlinearSolveAlgorithm
        detector::D
    end
    function SciMLBase.__init(p::NonlinearProblem, a::_HomotopySparseNewton; kw...)
        f = NonlinearFunction{false}(p.f.f; sparsity = a.detector)
        return init(
            NonlinearProblem(f, p.u0, p.p),
            NewtonRaphson(autodiff = ADTypes.AutoFiniteDiff()); kw...
        )
    end
    f_diag_stage1(u, p, t) = t == 0.125 ? -u : [-u[1] + 10u[2], -10u[1] - u[2]]
    prob = ODEProblem(f_diag_stage1, [1.0, 2.0], (0.0, 0.25))
    nl = HomotopyNonlinearSolveAlg(
        NonlinearSolveBase.HomotopySweep(
            inner = _HomotopySparseNewton(TracerSparsityDetector())
        )
    )
    sol = solve(prob, ImplicitEuler(nlsolve = nl); dt = 0.125, adaptive = false)
    @test sol.retcode == SciMLBase.ReturnCode.Success
    @test sol.t[end] == 0.25
    @test sol.u[end] ≈ [1.13934929, 0.31430325] rtol = 1.0e-6
end
