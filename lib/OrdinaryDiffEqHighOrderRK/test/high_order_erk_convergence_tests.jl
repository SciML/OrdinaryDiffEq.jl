# This definitely needs cleaning
using OrdinaryDiffEqHighOrderRK, ODEProblemLibrary, DiffEqDevTools
using Test, Random, SciMLBase
Random.seed!(100)

dts5 = 1 .// 2 .^ (3:-1:1)
testTol = 0.2

@testset "Explicit Solver Convergence Tests ($(["out-of-place", "in-place"][i]))" for i in 1:2
    prob = (
        ODEProblemLibrary.prob_ode_linear,
        ODEProblemLibrary.prob_ode_2Dlinear,
    )[i]

    sim3 = test_convergence(dts5, prob, PFRK87())
    @test sim3.𝒪est[:l∞] ≈ 8.4 atol = 0.2
end

@testset "PFRK87 adaptive error estimate (#4403)" begin
    prob_const = ODEProblem((u, p, t) -> one(u), 0.0, (0.0, 1.0))
    sol = solve(prob_const, PFRK87(); abstol = 1.0e-6, reltol = 1.0e-6)
    @test SciMLBase.successful_retcode(sol)
    @test sol.stats.naccept < 20
    @test sol.u[end] ≈ 1.0

    prob_decay = ODEProblem((u, p, t) -> -u, 1.0, (0.0, 1.0))
    errs = map((1.0e-4, 1.0e-8)) do tol
        s = solve(prob_decay, PFRK87(); abstol = tol, reltol = tol)
        @test SciMLBase.successful_retcode(s)
        abs(s.u[end] - exp(-1.0))
    end
    @test errs[2] < 1.0e-9
end

@testset "DP8 BigFloat node precision (#5133)" begin
    setprecision(BigFloat, 256) do
        tab = OrdinaryDiffEqHighOrderRK.DP8ConstantCache(BigFloat, BigFloat)
        @test abs(tab.c4 - (6 - sqrt(BigFloat(6))) / 10 * tab.c6) < big"1e-70"
        @test abs(tab.c5 - (6 + sqrt(BigFloat(6))) / 10 * tab.c6) < big"1e-70"

        tab_f16 = OrdinaryDiffEqHighOrderRK.DP8ConstantCache(BigFloat, Float16)
        @test tab_f16.c4 === Float16((6 - sqrt(BigFloat(6))) / 30)
        @test tab_f16.c5 === Float16((6 + sqrt(BigFloat(6))) / 30)

        tab_f64 = OrdinaryDiffEqHighOrderRK.DP8ConstantCache(BigFloat, Float64)
        @test tab_f64.c4 === Float64((6 - sqrt(BigFloat(6))) / 30)
        @test tab_f64.c5 === Float64((6 + sqrt(BigFloat(6))) / 30)
    end
end

# Promotes like a symbolic number: mixing it with a float does not give a float.
struct NonFloatReal <: Real
    value::Float64
end
Base.promote_rule(::Type{NonFloatReal}, ::Type{<:Real}) = NonFloatReal
Base.:*(x::NonFloatReal, y::NonFloatReal) = NonFloatReal(x.value * y.value)

@testset "DP8 nodes for a non-float number type (#5133)" begin
    tab = OrdinaryDiffEqHighOrderRK.DP8ConstantCache(Float64, NonFloatReal)
    @test tab.c4.value ≈ (6 - sqrt(6)) / 30
    @test tab.c5.value ≈ (6 + sqrt(6)) / 30
end

# Real wrapper with Integer/Rational/BigFloat constructors and no Float64 constructor.
struct StrictReal <: Real
    value::Float64
    StrictReal(x::StrictReal) = new(x.value)
    StrictReal(x::Integer) = new(Float64(x))
    StrictReal(x::Rational) = new(Float64(x))
    StrictReal(x::BigFloat) = new(Float64(x))
    StrictReal(::Val{:wrap}, x::Float64) = new(x)
end
_wrap_strict(x::Real) = StrictReal(Val(:wrap), Float64(x))

Base.Float64(x::StrictReal) = x.value
Base.BigFloat(x::StrictReal) = BigFloat(x.value)
Base.Rational(x::StrictReal) = rationalize(x.value)
Base.float(x::StrictReal) = x.value
Base.real(x::StrictReal) = x
Base.zero(::Type{StrictReal}) = StrictReal(0)
Base.one(::Type{StrictReal}) = StrictReal(1)
Base.zero(::StrictReal) = StrictReal(0)
Base.one(::StrictReal) = StrictReal(1)
Base.oneunit(::Type{StrictReal}) = StrictReal(1)
Base.eps(::Type{StrictReal}) = _wrap_strict(eps(Float64))
Base.eps(::StrictReal) = eps(StrictReal)
Base.:+(x::StrictReal, y::StrictReal) = _wrap_strict(x.value + y.value)
Base.:-(x::StrictReal, y::StrictReal) = _wrap_strict(x.value - y.value)
Base.:*(x::StrictReal, y::StrictReal) = _wrap_strict(x.value * y.value)
Base.:/(x::StrictReal, y::StrictReal) = _wrap_strict(x.value / y.value)
Base.:-(x::StrictReal) = _wrap_strict(-x.value)
Base.:<(x::StrictReal, y::StrictReal) = x.value < y.value
Base.:<=(x::StrictReal, y::StrictReal) = x.value <= y.value
Base.abs(x::StrictReal) = _wrap_strict(abs(x.value))
Base.muladd(x::StrictReal, y::StrictReal, z::StrictReal) = _wrap_strict(muladd(x.value, y.value, z.value))
Base.isfinite(x::StrictReal) = isfinite(x.value)
Base.rtoldefault(::Type{StrictReal}) = eps(Float64)
for T in (Integer, Rational, BigFloat)
    @eval begin
        Base.:+(x::StrictReal, y::$T) = x + StrictReal(y)
        Base.:+(x::$T, y::StrictReal) = StrictReal(x) + y
        Base.:-(x::StrictReal, y::$T) = x - StrictReal(y)
        Base.:-(x::$T, y::StrictReal) = StrictReal(x) - y
        Base.:*(x::StrictReal, y::$T) = x * StrictReal(y)
        Base.:*(x::$T, y::StrictReal) = StrictReal(x) * y
        Base.:/(x::StrictReal, y::$T) = x / StrictReal(y)
        Base.:/(x::$T, y::StrictReal) = StrictReal(x) / y
        Base.:<(x::StrictReal, y::$T) = x < StrictReal(y)
        Base.:<(x::$T, y::StrictReal) = StrictReal(x) < y
        Base.:<=(x::StrictReal, y::$T) = x <= StrictReal(y)
        Base.:<=(x::$T, y::StrictReal) = StrictReal(x) <= y
    end
end
Base.:+(x::StrictReal, y::Float64) = _wrap_strict(x.value + y)
Base.:+(x::Float64, y::StrictReal) = _wrap_strict(x + y.value)
Base.:-(x::StrictReal, y::Float64) = _wrap_strict(x.value - y)
Base.:-(x::Float64, y::StrictReal) = _wrap_strict(x - y.value)
Base.:*(x::StrictReal, y::Float64) = _wrap_strict(x.value * y)
Base.:*(x::Float64, y::StrictReal) = _wrap_strict(x * y.value)
Base.:/(x::StrictReal, y::Float64) = _wrap_strict(x.value / y)
Base.:/(x::Float64, y::StrictReal) = _wrap_strict(x / y.value)
Base.:<(x::StrictReal, y::Float64) = x.value < y
Base.:<(x::Float64, y::StrictReal) = x < y.value
Base.:<=(x::StrictReal, y::Float64) = x.value <= y
Base.:<=(x::Float64, y::StrictReal) = x <= y.value
Base.muladd(x::StrictReal, y::Float64, z::Float64) = _wrap_strict(muladd(x.value, y, z))
Base.muladd(x::Float64, y::StrictReal, z::StrictReal) = _wrap_strict(muladd(x, y.value, z.value))
Base.muladd(x::StrictReal, y::StrictReal, z::Float64) = _wrap_strict(muladd(x.value, y.value, z))
Base.promote_rule(::Type{StrictReal}, ::Type{<:Integer}) = StrictReal
Base.promote_rule(::Type{StrictReal}, ::Type{<:Rational}) = StrictReal
Base.promote_rule(::Type{StrictReal}, ::Type{BigFloat}) = StrictReal
Base.promote_rule(::Type{StrictReal}, ::Type{Float64}) = StrictReal

@testset "DP8 custom Real without Float64 constructor (#5133)" begin
    @test !hasmethod(StrictReal, Tuple{Float64})
    tab = OrdinaryDiffEqHighOrderRK.DP8ConstantCache(StrictReal, StrictReal)
    @test tab.c4 isa StrictReal
    @test tab.c5 isa StrictReal
    prob = ODEProblem((u, p, t) -> u, StrictReal(1), (StrictReal(0), StrictReal(1 // 10)))
    sol = solve(
        prob, DP8(); dt = StrictReal(1 // 20), adaptive = false, dense = false,
        save_everystep = false
    )
    @test SciMLBase.successful_retcode(sol)
    @test Float64(sol.u[end]) ≈ exp(0.1) atol = 1.0e-8
end
