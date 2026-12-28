using DiffEqBase
using Enzyme
using Test

function _const_rhs!(du, u, p, t)
    du[1] = -p[1] * u[1] + p[2] * u[2]
    du[2] = p[1] * u[1] - p[2] * u[2]
    return nothing
end

const _WRAP_ARGS_TYPE = Tuple{Vector{Float64}, Vector{Float64}, Vector{Float64}, Float64}
const _WRAP_RET_TYPE = Nothing

function _eval_wrapped(u, p)
    fw = DiffEqBase._wrap_function_wrapper(_const_rhs!, _WRAP_ARGS_TYPE, _WRAP_RET_TYPE)
    du = similar(u)
    fw(du, u, p, 0.0)
    return sum(abs2, du)
end

function _eval_active_closure(a, u)
    rhs!(du, u, p, t) = (du[1] = a[1] * u[1]; du[2] = a[2] * u[2]; nothing)
    fw = DiffEqBase._wrap_function_wrapper(rhs!, _WRAP_ARGS_TYPE, _WRAP_RET_TYPE)
    du = similar(u)
    fw(du, u, Float64[], 0.0)
    return sum(abs2, du)
end

@testset "DiffEqBaseEnzymeCoreExt _wrap_function_wrapper" begin
    u0 = [1.0, 0.5]
    p0 = [0.3, 0.2]

    # Expected: du = [-0.2, 0.2], sum(abs2, du) = 0.08
    # d(sum(abs2, du))/du = 2 * [-0.2, 0.2]' * [-p1 p2; p1 -p2]
    # = 2 * [0.2*p1 + 0.2*p1, -0.2*p2 - 0.2*p2] = [0.8*p1, -0.8*p2] = [0.24, -0.16]
    # d/dp = 2 * [0.2*u1 + 0.2*u1, -0.2*u2 - 0.2*u2] = [0.8*u1, -0.8*u2] = [0.8, -0.4]
    @testset "Reverse with constant rhs" begin
        du = zero(u0)
        dp = zero(p0)
        Enzyme.autodiff(
            Enzyme.Reverse, _eval_wrapped, Active,
            Duplicated(u0, du), Duplicated(p0, dp)
        )
        @test du ≈ [0.24, -0.16]
        @test dp ≈ [0.8, -0.4]
    end

    @testset "Forward and BatchForward with constant rhs" begin
        du_dir = [1.0, -0.5]
        dp_dir = [0.25, 0.75]
        df, fval = Enzyme.autodiff(
            Enzyme.ForwardWithPrimal, _eval_wrapped, Duplicated,
            Duplicated(u0, du_dir), Duplicated(p0, dp_dir)
        )
        @test fval ≈ 0.08
        @test df ≈ 0.24 * 1.0 + (-0.16) * (-0.5) + 0.8 * 0.25 + (-0.4) * 0.75

        du_dir2 = [-0.2, 0.4]
        dp_dir2 = [-0.5, 0.1]
        bdf, bfval = Enzyme.autodiff(
            Enzyme.ForwardWithPrimal, _eval_wrapped, BatchDuplicated,
            BatchDuplicated(u0, (du_dir, du_dir2)),
            BatchDuplicated(p0, (dp_dir, dp_dir2))
        )
        @test bfval ≈ 0.08
        @test bdf[1] ≈ df
        @test bdf[2] ≈ 0.24 * (-0.2) + (-0.16) * 0.4 + 0.8 * (-0.5) + (-0.4) * 0.1
    end

    @testset "Active closed-over rhs throws helpful error" begin
        a = [0.3, 0.2]
        da = zero(a)
        du = zero(u0)
        @test_throws ErrorException Enzyme.autodiff(
            Enzyme.Reverse, _eval_active_closure, Active,
            Duplicated(a, da), Duplicated(u0, du)
        )
        @test_throws ErrorException Enzyme.autodiff(
            Enzyme.Forward, _eval_active_closure, Duplicated,
            Duplicated(a, [1.0, 0.0]), Duplicated(u0, [0.0, 0.0])
        )
    end
end
