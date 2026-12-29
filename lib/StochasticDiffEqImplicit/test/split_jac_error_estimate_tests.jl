using StochasticDiffEqImplicit
using OrdinaryDiffEqCore: get_EEst
using SciMLBase: SDEFunction, SplitSDEFunction, SplitSDEProblem, init, solve, step!,
    successful_retcode, MatrixOperator, isinplace
using ADTypes: AutoFiniteDiff
using LinearAlgebra: Diagonal
using LinearSolve: KrylovJL_GMRES
using StaticArrays: SMatrix, SVector
using Test

no_noise(u, p, t) = zero(u)
no_noise!(du, u, p, t) = (du .= zero(eltype(u)); nothing)

function warm_split_callbacks(integrator)
    # Warm the nested SciMLBase calls independently of the solver's step.
    (; f, uprev, p, t) = integrator
    du = similar(uprev)
    f.f1(du, uprev, p, t)
    f.f2(du, uprev, p, t)
    f(du, uprev, p, t)
    return nothing
end

function measure_warmed_step(integrator, measure)
    step!(integrator)
    step!(integrator)
    return measure(integrator)
end

# These methods step `f1 + f2`. A supplied `jac` or `jvp` is that of `f1` only, so the
# drift estimate `dt^2 / 2 * J * f(uprev)` must still include the action of `f2`.
@testset "Split drift estimate includes f2 when jac is supplied" begin
    f1(u, p, t) = [100 * (1 - u[1]), zero(u[2])]
    f2(u, p, t) = [zero(u[1]), -5u[2]]
    jac(u, p, t) = [-100.0 0.0; 0.0 0.0]
    f1!(du, u, p, t) = (du .= f1(u, p, t); nothing)
    f2!(du, u, p, t) = (du .= f2(u, p, t); nothing)
    jac!(J, u, p, t) = (J .= jac(u, p, t); nothing)
    u0 = ones(2)
    # J of f1 + f2 is diag(-100, -5). At u0 the drift is [0, -5], so J * f = [0, 25].
    Jf = [0.0, 25.0]

    @testset "$(nameof(Alg)), iip = $iip" for Alg in (ISSEM, ImplicitEM, ImplicitRKMil),
            iip in (false, true)

        f = if iip
            SplitSDEFunction{true}(SDEFunction{true}(f1!, no_noise!; jac = jac!), f2!, no_noise!)
        else
            SplitSDEFunction{false}(f1, f2, no_noise; jac)
        end
        autodiff = iip ? AutoFiniteDiff() : nothing
        alg = autodiff === nothing ? Alg() : Alg(; autodiff)
        integrator = init(
            SplitSDEProblem(f, u0, (0.0, 0.1)), alg;
            dt = 0.1, abstol = 1.0e-6, reltol = 1.0e-3
        )
        step!(integrator)
        (; delta, abstol, reltol) = integrator.opts
        Ed = delta * integrator.t^2 / 2 .* Jf
        scale = abstol .+ max.(abs.(u0), abs.(integrator.u)) .* reltol
        @test integrator.stats.nreject > 0
        @test get_EEst(integrator) ≈ sqrt(sum(abs2, Ed ./ scale) / 2) rtol = 1.0e-2
        sol = solve!(integrator)
        @test successful_retcode(sol)
        @test sol.u[end][2] ≈ exp(-0.5) rtol = 1.0e-2
    end
end

@testset "A split drift with a supplied jac need not accept dual numbers" begin
    f1(u::Vector{Float64}, p, t) = -2u
    f1(du::Vector{Float64}, u::Vector{Float64}, p, t) = (du .= -2 .* u; nothing)
    f2(u::Vector{Float64}, p, t) = u ./ 4
    f2(du::Vector{Float64}, u::Vector{Float64}, p, t) = (du .= u ./ 4; nothing)
    jac(u, p, t) = [-2.0 0.0; 0.0 -2.0]
    jac!(J, u, p, t) = (J .= jac(u, p, t); nothing)
    u0 = ones(2)
    # Full drift is -1.75 u, Jacobian -1.75 I, so J * f at u0 is 3.0625 * ones(2).
    Jf = fill(3.0625, 2)

    @testset "$(nameof(Alg)), iip = $iip" for Alg in (ISSEM, ImplicitEM), iip in (false, true)
        f = if iip
            SplitSDEFunction{true}(SDEFunction{true}(f1, no_noise!; jac = jac!), f2, no_noise!)
        else
            SplitSDEFunction{false}(SDEFunction{false}(f1, no_noise; jac), f2, no_noise)
        end
        autodiff = iip ? AutoFiniteDiff() : nothing
        alg = autodiff === nothing ? Alg() : Alg(; autodiff)
        integrator = init(
            SplitSDEProblem(f, u0, (0.0, 0.1)), alg;
            dt = 0.01, abstol = 1.0e-6, reltol = 1.0e-3
        )
        step!(integrator)
        (; delta, abstol, reltol) = integrator.opts
        Ed = delta * integrator.t^2 / 2 .* Jf
        scale = abstol .+ max.(abs.(u0), abs.(integrator.u)) .* reltol
        @test integrator.t == 0.01
        @test get_EEst(integrator) ≈ sqrt(sum(abs2, Ed ./ scale) / 2) rtol = 1.0e-3
        @test successful_retcode(solve!(integrator))
    end
end

@testset "Split jac estimate keeps a small f2 component" begin
    a = 1.0e-10
    f1(u, p, t) = [zero(u[1]), -p * tanh(u[2] / p)]
    f2(u, p, t) = [-0.5 * (u[1] - 1), zero(u[2])]
    jac(u, p, t) = [0.0 0.0; 0.0 -sech(u[2] / p)^2]
    u0 = [1.0, a]
    integrator = init(
        SplitSDEProblem(SplitSDEFunction{false}(f1, f2, no_noise; jac), u0, (0.0, 0.1), a),
        ISSEM(); dt = 0.1, reltol = 1.0e-4, abstol = a * 1.0e-6
    )
    step!(integrator)
    # f2 does not act on the second component, so J * f = [0.5, a * tanh(1) * sech(1)^2]
    # and the scaled second component dominates at this tolerance.
    Ed = integrator.opts.delta * integrator.t^2 / 2 * a * tanh(1) * sech(1)^2
    @test integrator.stats.nreject > 0
    @test get_EEst(integrator) ≈ Ed / (integrator.opts.abstol + a * integrator.opts.reltol) /
        sqrt(2) rtol = 1.0e-2
end

@testset "Split jac estimate keeps a mixed-scale f2 product" begin
    a = 1.0e-12
    f1(u, p, t) = [one(u[1]), 1 + a]
    # ∂f2₂/∂u₂ = -1/a, so a directional product that drops the small f₂ component
    # loses an O(1) contribution. A shared FD step set by ||f|| leaves u₂ unmoved.
    f2(u, p, t) = [zero(u[1]), -(u[2] - 1) / a - 1]
    f2_f64(u::Vector{Float64}, p, t) = [0.0, -(u[2] - 1) / a - 1]
    jac(u, p, t) = zero(u) * zero(u)'
    u0 = ones(2)
    Jf = [0.0, -1.0]

    @testset "$label" for (label, f2use) in (("generic f2", f2), ("Float64 f2", f2_f64))
        integrator = init(
            SplitSDEProblem(SplitSDEFunction{false}(f1, f2use, no_noise; jac), u0, (0.0, 0.01)),
            ISSEM(); dt = 0.01, abstol = 1.0e-6, reltol = 1.0e-3
        )
        step!(integrator)
        (; delta, abstol, reltol) = integrator.opts
        Ed = delta * integrator.t^2 / 2 .* Jf
        scale = abstol .+ max.(abs.(u0), abs.(integrator.u)) .* reltol
        @test get_EEst(integrator) ≈ sqrt(sum(abs2, Ed ./ scale) / 2) rtol = 1.0e-2
    end
end

@testset "Split drift estimate includes f2 when jvp is supplied" begin
    f1!(du, u, p, t) = (du[1] = 100 * (1 - u[1]); du[2] = 0; nothing)
    f2!(du, u, p, t) = (du[1] = 0; du[2] = -5u[2]; nothing)
    function jvp!(Jv, v, u, p, t)
        Jv[1] = -100 * v[1]
        Jv[2] = 0
        return nothing
    end
    u0 = ones(2)
    # The matrix-free product uses the jvp of f1, so J * f at u0 is [0, 0] unless
    # the estimator adds Df2 * f = [0, 25].
    Jf = [0.0, 25.0]
    f = SplitSDEFunction{true}(SDEFunction{true}(f1!, no_noise!; jvp = jvp!), f2!, no_noise!)
    integrator = init(
        SplitSDEProblem(f, u0, (0.0, 0.1)),
        ImplicitEM(; linsolve = KrylovJL_GMRES(), autodiff = AutoFiniteDiff());
        dt = 0.1, abstol = 1.0e-6, reltol = 1.0e-3
    )
    step!(integrator)
    (; delta, abstol, reltol) = integrator.opts
    Ed = delta * integrator.t^2 / 2 .* Jf
    scale = abstol .+ max.(abs.(u0), abs.(integrator.u)) .* reltol
    @test integrator.stats.nreject > 0
    @test get_EEst(integrator) ≈ sqrt(sum(abs2, Ed ./ scale) / 2) rtol = 1.0e-2
    sol = solve!(integrator)
    @test successful_retcode(sol)
    @test sol.u[end][2] ≈ exp(-0.5) rtol = 1.0e-2
end

@testset "Diagonal split jac does not form a dense f2 Jacobian" begin
    f1(u, p, t) = -2 .* u
    f2(u, p, t) = u ./ 4
    jac(u, p, t) = Diagonal(fill(-2.0, length(u)))
    function step_cost(n)
        f = SplitSDEFunction{false}(SDEFunction{false}(f1, no_noise; jac), f2, no_noise)
        integrator = init(
            SplitSDEProblem(f, ones(n), (0.0, 1.0)), ISSEM();
            dt = 0.01, dtmax = 0.01, abstol = 1.0e-3, reltol = 0.1, save_everystep = false
        )
        step!(integrator)
        step!(integrator)
        nf = integrator.stats.nf
        return @allocated(step!(integrator)), integrator.stats.nf - nf
    end
    step_cost(8)
    (bytes, nf), (bytes2, nf2) = step_cost(512), step_cost(1024)
    @test bytes2 < 2.5 * bytes
    @test nf2 == nf
end

@testset "Split jac with matrix-free KrylovJL_GMRES does not double-count f2" begin
    f1!(du, u, p, t) = (du[1] = 100 * (1 - u[1]); du[2] = 0; nothing)
    f2!(du, u, p, t) = (du[1] = 0; du[2] = -5 * u[2]; nothing)
    jac!(J, u, p, t) = (J .= [-100.0 0.0; 0.0 0.0]; nothing)
    u0 = ones(2)
    Jf = [0.0, 25.0]
    f = SplitSDEFunction{true}(SDEFunction{true}(f1!, no_noise!; jac = jac!), f2!, no_noise!)

    @testset "$(nameof(Alg)) matrix-free" for Alg in (ImplicitEM, ImplicitEulerHeun, ImplicitRKMil)
        integrator = init(
            SplitSDEProblem(f, u0, (0.0, 0.1)),
            Alg(; linsolve = KrylovJL_GMRES(), autodiff = AutoFiniteDiff());
            dt = 0.01, abstol = 1.0e-6, reltol = 1.0e-3
        )
        step!(integrator)
        (; delta, abstol, reltol) = integrator.opts
        Ed = delta * integrator.t^2 / 2 .* Jf
        scale = abstol .+ max.(abs.(u0), abs.(integrator.u)) .* reltol
        @test get_EEst(integrator) ≈ sqrt(sum(abs2, Ed ./ scale) / 2) rtol = 1.0e-2
    end

    @testset "ImplicitEM concrete_jac = true" begin
        integrator = init(
            SplitSDEProblem(f, u0, (0.0, 0.1)),
            ImplicitEM(; linsolve = KrylovJL_GMRES(), concrete_jac = true, autodiff = AutoFiniteDiff());
            dt = 0.01, abstol = 1.0e-6, reltol = 1.0e-3
        )
        step!(integrator)
        (; delta, abstol, reltol) = integrator.opts
        Ed = delta * integrator.t^2 / 2 .* Jf
        scale = abstol .+ max.(abs.(u0), abs.(integrator.u)) .* reltol
        @test get_EEst(integrator) ≈ sqrt(sum(abs2, Ed ./ scale) / 2) rtol = 1.0e-2
    end

    @testset "Scalar Float64 split jac ($(nameof(Alg)))" for Alg in (ISSEM, ImplicitEM)
        f1s(u, p, t) = 100 * (1 - u)
        f2s(u, p, t) = -5u
        jacs(u, p, t) = -100.0
        fs = SplitSDEFunction{false}(SDEFunction{false}(f1s, no_noise; jac = jacs), f2s, no_noise)
        integrator = init(
            SplitSDEProblem(fs, 1.0, (0.0, 0.1)), Alg();
            dt = 0.01, abstol = 1.0e-6, reltol = 1.0e-3
        )
        step!(integrator)
        (; delta, abstol, reltol) = integrator.opts
        Ed = delta * integrator.t^2 / 2 * 525.0
        scale = abstol + max(abs(1.0), abs(integrator.u)) * reltol
        @test get_EEst(integrator) ≈ abs(Ed / scale) rtol = 1.0e-2
    end
end

@testset "A supplied Jacobian operator includes the split f2 action" begin
    f1!(du, u, p, t) = (du[1] = 100 * (1 - u[1]); du[2] = 0; nothing)
    f2!(du, u, p, t) = (du[1] = 0; du[2] = -5u[2]; nothing)
    jac_prototype = MatrixOperator(Diagonal([-100.0, 0.0]))
    f1 = SDEFunction{true}(f1!, no_noise!; jac_prototype)
    f = SplitSDEFunction{true}(f1, f2!, no_noise!)
    u0 = ones(2)

    @testset "$(nameof(Alg))" for Alg in (ISSEM, ImplicitEM, ImplicitEulerHeun, ImplicitRKMil)
        integrator = init(
            SplitSDEProblem(f, u0, (0.0, 0.1)),
            Alg(; linsolve = KrylovJL_GMRES(), autodiff = AutoFiniteDiff());
            dt = 0.01, abstol = 1.0e-6, reltol = 1.0e-3
        )
        step!(integrator)
        (; delta, abstol, reltol) = integrator.opts
        Ed = delta * integrator.t^2 / 2 .* [0.0, 25.0]
        scale = abstol .+ max.(abs.(u0), abs.(integrator.u)) .* reltol
        @test get_EEst(integrator) ≈ sqrt(sum(abs2, Ed ./ scale) / 2) rtol = 1.0e-2
    end
end

struct DirtyVector <: AbstractVector{Float64}
    data::Vector{Float64}
end
Base.size(v::DirtyVector) = size(v.data)
Base.getindex(v::DirtyVector, i::Int) = v.data[i]
Base.setindex!(v::DirtyVector, x, i::Int) = (v.data[i] = x; v)
Base.IndexStyle(::Type{DirtyVector}) = IndexLinear()
Base.similar(v::DirtyVector) = similar(v, eltype(v), size(v))
function Base.similar(::DirtyVector, ::Type{T}, dims::Dims{1}) where {T <: AbstractFloat}
    return DirtyVector(fill(T(NaN), dims))
end
function Base.similar(::DirtyVector, ::Type{T}, dims::Dims) where {T <: AbstractFloat}
    return fill(T(NaN), dims)
end
Base.similar(::DirtyVector, ::Type{T}, dims::Dims) where {T} = Array{T}(undef, dims)

@testset "In-place partial-write f2 receives zero-initialized output" begin
    f1!(du, u, p, t) = (du[1] = 100 * (1 - u[1]); du[2] = 0; nothing)
    f2!(du, u, p, t) = (du[2] = -5 * u[2]; nothing)
    jac!(J, u, p, t) = (J .= [-100.0 0.0; 0.0 0.0]; nothing)
    f2_fn = SDEFunction{true}(f2!, no_noise!)
    out = StochasticDiffEqImplicit.eval_f2(f2_fn, DirtyVector([1.0, 1.0]), nothing, 0.0)
    @test out[1] == 0.0
    @test out[2] == -5.0

    u0 = DirtyVector([1.0, 1.0])
    Jf = [0.0, 25.0]
    f = SplitSDEFunction{true}(SDEFunction{true}(f1!, no_noise!; jac = jac!), f2!, no_noise!)

    @testset "$(nameof(Alg))" for Alg in (ISSEM, ImplicitEM)
        integrator = init(
            SplitSDEProblem(f, u0, (0.0, 0.1)), Alg(; autodiff = AutoFiniteDiff());
            dt = 0.01, abstol = 1.0e-6, reltol = 1.0e-3
        )
        step!(integrator)
        (; delta, abstol, reltol) = integrator.opts
        Ed = delta * integrator.t^2 / 2 .* Jf
        scale = abstol .+ max.(abs.(u0), abs.(integrator.u)) .* reltol
        @test !isnan(get_EEst(integrator))
        @test get_EEst(integrator) ≈ sqrt(sum(abs2, Ed ./ scale) / 2) rtol = 1.0e-2
        @test successful_retcode(solve!(integrator))
    end
end

@testset "Immutable SVector states work in split FD fallback" begin
    @testset "Mixed-scale f2 ($(nameof(Alg)))" for Alg in (ISSEM, ImplicitEM)
        a = 1.0e-12
        f1(u, p, t) = SVector(one(u[1]), 1 + a)
        f2(u, p, t) = SVector(zero(u[1]), -(u[2] - 1) / a - 1)
        jac(u, p, t) = SMatrix{2, 2}(0.0, 0.0, 0.0, 0.0)
        u0 = SVector(1.0, 1.0)
        Jf = SVector(0.0, -1.0)
        integrator = init(
            SplitSDEProblem(SplitSDEFunction{false}(f1, f2, no_noise; jac), u0, (0.0, 0.01)),
            Alg(); dt = 0.01, abstol = 1.0e-6, reltol = 1.0e-3
        )
        step!(integrator)
        (; delta, abstol, reltol) = integrator.opts
        Ed = delta * integrator.t^2 / 2 .* Jf
        scale = abstol .+ max.(abs.(u0), abs.(integrator.u)) .* reltol
        @test get_EEst(integrator) ≈ sqrt(sum(abs2, Ed ./ scale) / 2) rtol = 1.0e-2
    end

    @testset "Small dt = 1e-20 ($(nameof(Alg)))" for Alg in (ISSEM, ImplicitEM)
        f1(u, p, t) = SVector(100 * (1 - u[1]), zero(u[2]))
        f2(u, p, t) = SVector(zero(u[1]), -5u[2])
        jac(u, p, t) = SMatrix{2, 2}(-100.0, 0.0, 0.0, 0.0)
        u0 = SVector(1.0, 1.0)
        Jf = SVector(0.0, 25.0)
        integrator = init(
            SplitSDEProblem(SplitSDEFunction{false}(f1, f2, no_noise; jac), u0, (0.0, 1.0e-18)),
            Alg(); dt = 1.0e-20, abstol = 1.0e-6, reltol = 1.0e-3
        )
        step!(integrator)
        (; delta, abstol, reltol) = integrator.opts
        Ed = delta * integrator.t^2 / 2 .* Jf
        scale = abstol .+ max.(abs.(u0), abs.(integrator.u)) .* reltol
        @test integrator.t == 1.0e-20
        @test get_EEst(integrator) ≈ sqrt(sum(abs2, Ed ./ scale) / 2) rtol = 1.0e-2
    end
end

@testset "Domain boundary in f2 does not throw DomainError in fallback" begin
    @testset "Left boundary step! ($(nameof(Alg)), iip = $iip)" for Alg in (ISSEM, ImplicitEM),
            iip in (false, true)

        dt = 1.0e-20
        f1(u, p, t) = [-1.0, 0.0]
        f2(u, p, t) = [sqrt(u[1]), -5u[2]]
        jac(u, p, t) = zeros(2, 2)
        f1!(du, u, p, t) = (du[1] = -1.0; du[2] = 0.0; nothing)
        f2!(du, u, p, t) = (du[1] = sqrt(u[1]); du[2] = -5u[2]; nothing)
        jac!(J, u, p, t) = (fill!(J, 0.0); nothing)
        f = if iip
            SplitSDEFunction{true}(SDEFunction{true}(f1!, no_noise!; jac = jac!), f2!, no_noise!)
        else
            SplitSDEFunction{false}(SDEFunction{false}(f1, no_noise; jac), f2, no_noise)
        end
        alg = iip ? Alg(; autodiff = AutoFiniteDiff()) : Alg()
        integrator = init(
            SplitSDEProblem(f, [1.0e-12, 1.0], (0.0, 10 * dt)), alg;
            dt, abstol = 1.0e-6, reltol = 1.0e-3
        )
        step!(integrator)
        @test isfinite(get_EEst(integrator))
        @test get_EEst(integrator) > 0
    end

    @testset "Left boundary direct fd_directional at dt = 1e-10" begin
        f1(u, p, t) = [-1.0, 0.0]
        f2(u, p, t) = [sqrt(u[1]), -5u[2]]
        jac(u, p, t) = zeros(2, 2)
        u0 = [1.0e-12, 1.0]
        f = SplitSDEFunction{false}(SDEFunction{false}(f1, no_noise; jac), f2, no_noise)
        integrator = init(
            SplitSDEProblem(f, u0, (0.0, 1.0e-18)), ISSEM();
            dt = 1.0e-20, abstol = 1.0e-6, reltol = 1.0e-3
        )
        v = f(u0, nothing, 0.0)
        Jv = StochasticDiffEqImplicit.fd_directional(integrator, f.f2, u0, v, nothing, 0.0, 1.0e-10)
        @test all(isfinite, Jv)
        @test Jv[2] ≈ 25.0 rtol = 1.0e-2
    end

    @testset "Opposing two-variable boundary direct fd_directional" begin
        f1(u, p, t) = [-1.0, 1.0]
        f2(u, p, t) = [sqrt(u[1]), sqrt(u[2])]
        jac(u, p, t) = zeros(2, 2)
        u0 = [1.0e-12, 1.0e-12]
        f = SplitSDEFunction{false}(SDEFunction{false}(f1, no_noise; jac), f2, no_noise)
        integrator = init(
            SplitSDEProblem(f, u0, (0.0, 1.0e-18)), ISSEM();
            dt = 1.0e-20, abstol = 1.0e-6, reltol = 1.0e-3
        )
        v = f(u0, nothing, 0.0)
        Jv = StochasticDiffEqImplicit.fd_directional(integrator, f.f2, u0, v, nothing, 0.0, 1.0e-10)
        @test all(isfinite, Jv)
    end

    @testset "Right boundary" begin
        f1(u, p, t) = [1.0, 0.0]
        f2(u, p, t) = [sqrt(1 - u[1]), -5u[2]]
        jac(u, p, t) = zeros(2, 2)
        integrator = init(
            SplitSDEProblem(
                SplitSDEFunction{false}(SDEFunction{false}(f1, no_noise; jac), f2, no_noise),
                [1.0 - 1.0e-12, 1.0], (0.0, 1.0e-18)
            ),
            ISSEM(); dt = 1.0e-20, abstol = 1.0e-6, reltol = 1.0e-3
        )
        step!(integrator)
        @test isfinite(get_EEst(integrator))
    end
end

@testset "In-place split drift estimate does not allocate per step" begin
    f1!(du, u, p, t) = (@. du = -2 * u; nothing)
    f2!(du, u, p, t) = (@. du = u / 4; nothing)
    function jac!(J, u, p, t)
        fill!(J, 0.0)
        @inbounds for i in axes(J, 1)
            J[i, i] = -2.0
        end
        return nothing
    end
    n = 64
    u0 = ones(n)
    f = SplitSDEFunction{true}(SDEFunction{true}(f1!, no_noise!; jac = jac!), f2!, no_noise!)

    function measure(integrator)
        uprev = copy(integrator.u)
        bytes = @allocated step!(integrator)
        (; delta, abstol, reltol) = integrator.opts
        Ed = delta * integrator.dt^2 / 2 .* ((-1.75)^2 .* uprev)
        scale = abstol .+ max.(abs.(uprev), abs.(integrator.u)) .* reltol
        return bytes, get_EEst(integrator), sqrt(sum(abs2, Ed ./ scale) / length(uprev))
    end

    @testset "$(nameof(Alg))" for Alg in (ImplicitEM, ISSEM)
        bytes, eest, expected = fetch(
            @async begin
                integrator = init(
                    SplitSDEProblem(f, copy(u0), (0.0, 1.0)),
                    Alg(; autodiff = AutoFiniteDiff());
                    dt = 0.01, dtmax = 0.01, adaptive = true,
                    abstol = 1.0e-3, reltol = 0.1, save_everystep = false
                )
                warm_split_callbacks(integrator)
                Base.invokelatest(measure_warmed_step, integrator, measure)
            end
        )
        @test bytes == 0
        @test eest ≈ expected rtol = 1.0e-2
    end
end

@testset "Split jac estimate updates after parameter mutation" begin
    f1!(du, u, p, t) = (du[1] = 100 * (1 - u[1]); du[2] = 0; nothing)
    f2!(du, u, p, t) = (du[1] = 0; du[2] = -p[1] * u[2]; nothing)
    jac!(J, u, p, t) = (J .= [-100.0 0.0; 0.0 0.0]; nothing)
    u0 = ones(2)
    p = [5.0]
    f = SplitSDEFunction{true}(SDEFunction{true}(f1!, no_noise!; jac = jac!), f2!, no_noise!)
    prob = SplitSDEProblem(f, u0, (0.0, 0.1), p)

    integrator = init(prob, ImplicitEM(; autodiff = AutoFiniteDiff()); dt = 0.01, abstol = 1.0e-6, reltol = 1.0e-3)
    step!(integrator)
    (; delta, abstol, reltol) = integrator.opts
    Ed1 = delta * integrator.t^2 / 2 .* [0.0, 25.0]
    scale1 = abstol .+ max.(abs.(u0), abs.(integrator.u)) .* reltol
    @test get_EEst(integrator) ≈ sqrt(sum(abs2, Ed1 ./ scale1) / 2) rtol = 1.0e-2

    p[1] = 10.0
    integrator2 = init(prob, ImplicitEM(; autodiff = AutoFiniteDiff()); dt = 0.01, abstol = 1.0e-6, reltol = 1.0e-3)
    step!(integrator2)
    Ed2 = delta * integrator2.t^2 / 2 .* [0.0, 100.0]
    scale2 = abstol .+ max.(abs.(u0), abs.(integrator2.u)) .* reltol
    @test get_EEst(integrator2) ≈ sqrt(sum(abs2, Ed2 ./ scale2) / 2) rtol = 1.0e-2
end

@testset "Split drift probes retry on the admissible side" begin
    a = 2.0^-40
    f1(u, p, t) = u isa SVector ? SVector(1.0, 1 + a) : [1.0, 1 + a]
    function f2(u, p, t)
        u[2] <= -1 || throw(ArgumentError("explicit drift requires u[2] <= -1"))
        drift = -u[2] - 2
        return u isa SVector ? SVector(0.0, drift) : [0.0, drift]
    end
    f1!(du, u, p, t) = (du[1] = 1; du[2] = 1 + a; nothing)
    f2!(du, u, p, t) = (du .= f2(u, p, t); nothing)
    jac(u, p, t) = u isa SVector ? zero(SMatrix{2, 2, Float64}) : zeros(2, 2)
    jac!(J, u, p, t) = (fill!(J, 0); nothing)
    @testset "$(nameof(Alg)), $kind" for Alg in (ISSEM, ImplicitEM),
            kind in (:vector, :static, :inplace)
        u0 = kind === :static ? SVector(1.0, -1.0) : [1.0, -1.0]
        f = if kind === :inplace
            SplitSDEFunction{true}(SDEFunction{true}(f1!, no_noise!; jac = jac!), f2!, no_noise!)
        else
            SplitSDEFunction{false}(SDEFunction{false}(f1, no_noise; jac), f2, no_noise)
        end
        dt = 1.0e-17
        integrator = init(
            SplitSDEProblem(f, u0, (0.0, 2dt)), Alg(; autodiff = AutoFiniteDiff());
            dt, abstol = 1.0e-6, reltol = 1.0e-3
        )
        step!(integrator)
        (; delta, abstol, reltol) = integrator.opts
        @test integrator.t == dt
        @test integrator.u[2] <= -1
        @test get_EEst(integrator) ≈ delta * dt^2 * a / (2sqrt(2) * (abstol + reltol)) rtol = 1.0e-2
    end
end

@testset "Split drift groups unresolved directions of similar scale" begin
    a = 2.0^-40
    function f1!(du, u, calls, t)
        fill!(du, a)
        du[1] = 1
        return nothing
    end
    function f2!(du, u, calls, t)
        calls[] += 1
        @. du = 1 - u
        du[1] = 0
        return nothing
    end
    f1(u, calls, t) = (du = similar(u); f1!(du, u, calls, t); du)
    f2(u, calls, t) = (du = similar(u); f2!(du, u, calls, t); du)
    jac(u, calls, t) = Diagonal(zero(u))
    jac!(J, u, calls, t) = (fill!(J, 0); nothing)

    function step_cost(alg, iip, n)
        f = if iip
            SplitSDEFunction{true}(
                SDEFunction{true}(f1!, no_noise!; jac_prototype = MatrixOperator(Diagonal(zeros(n)))),
                f2!, no_noise!
            )
        else
            SplitSDEFunction{false}(SDEFunction{false}(f1, no_noise; jac), f2, no_noise)
        end
        return measure_step(alg, f, n)
    end

    function measure(integrator)
        calls = integrator.p
        before = calls[]
        bytes = @allocated step!(integrator)
        (; delta, abstol, reltol) = integrator.opts
        n = length(integrator.u)
        expected = sqrt((n - 1) / n) * delta * integrator.dt^2 * a / (2 * (abstol + reltol))
        return bytes, calls[] - before, get_EEst(integrator), expected
    end

    function measure_step(alg, f, n)
        return fetch(
            @async begin
                calls = Ref(0)
                u0 = ones(n)
                dt = 1.0e-8
                integrator = init(
                    SplitSDEProblem(f, u0, (0.0, 1.0), calls), alg;
                    dt, dtmax = dt, abstol = 1.0e-6, reltol = 1.0e-3, save_everystep = false
                )
                isinplace(f) && warm_split_callbacks(integrator)
                Base.invokelatest(measure_warmed_step, integrator, measure)
            end
        )
    end

    @testset "$(nameof(Alg)), iip = $iip" for Alg in (ISSEM, ImplicitEM), iip in (false, true)
        alg = Alg(; autodiff = AutoFiniteDiff())
        _, calls, eest, expected = step_cost(alg, iip, 512)
        _, calls2, eest2, expected2 = step_cost(alg, iip, 4096)
        @test eest ≈ expected rtol = 1.0e-2
        @test eest2 ≈ expected2 rtol = 1.0e-2
        @test calls2 <= calls + 1
        if iip
            # Measure full-step allocations with a dense Jacobian and no operator solver.
            f = SplitSDEFunction{true}(SDEFunction{true}(f1!, no_noise!; jac = jac!), f2!, no_noise!)
            bytes, _, eest_dense, expected_dense = measure_step(alg, f, 64)
            @test eest_dense ≈ expected_dense rtol = 1.0e-2
            @test bytes == 0
        end
    end
end
