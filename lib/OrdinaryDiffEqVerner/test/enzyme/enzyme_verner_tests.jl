using DiffEqBase
using Enzyme
using EnzymeCore
using ForwardDiff
using LinearAlgebra: dot
using OrdinaryDiffEqCore
using OrdinaryDiffEqVerner
using OrdinaryDiffEqVerner:
    RKV76IIaTableau,
    Vern6ExtraStages, Vern6InterpolationCoefficients, Vern6Tableau,
    Vern7ExtraStages, Vern7InterpolationCoefficients, Vern7Tableau,
    Vern8ExtraStages, Vern8InterpolationCoefficients, Vern8Tableau,
    Vern9ExtraStages, Vern9InterpolationCoefficients, Vern9Tableau,
    _verner_lincomb, _verner_lincomb!,
    _verner_scaled_lincomb, _verner_scaled_lincomb!
using SciMLBase
using Test

const W1 = [1.5, -2.0, 0.7]
const W2 = [-0.8, 1.3, 2.2]
const SAVEAT_TS = collect(range(0.0, 1.0; length = 5))

@testset "OrdinaryDiffEqVerner Enzyme rules" begin
    @testset "Tableau types are inactive" begin
        for T in (
                Vern6Tableau{Float64, Float64},
                Vern6ExtraStages{Float64, Float64},
                Vern6InterpolationCoefficients{Float64},
                Vern7Tableau{Float64, Float64},
                Vern7ExtraStages{Float64, Float64},
                Vern7InterpolationCoefficients{Float64},
                Vern8Tableau{Float64, Float64},
                Vern8ExtraStages{Float64, Float64},
                Vern8InterpolationCoefficients{Float64},
                Vern9Tableau{Float64, Float64},
                Vern9ExtraStages{Float64, Float64},
                Vern9InterpolationCoefficients{Float64},
                RKV76IIaTableau{Float64, Float64},
            )
            @test EnzymeCore.EnzymeRules.inactive_type(T)
        end
    end

    y0 = [1.2, -0.5, 0.8]
    k1 = [0.3, -1.1, 0.4]
    k2 = [-0.7, 0.2, 0.9]
    k3 = [0.5, 0.6, -0.3]
    dt = 0.25
    cs = (0.2, -0.5, 0.8)

    @testset "Reverse rules" begin
        ref_lc(y0, dt, k1, k2, k3, cs) =
            dot(W1, y0 .+ dt .* (cs[1] .* k1 .+ cs[2] .* k2 .+ cs[3] .* k3))
        ref_slc(s, k1, k2, k3, cs) =
            dot(W1, (s === nothing ? 1.0 : s) .* (cs[1] .* k1 .+ cs[2] .* k2 .+ cs[3] .* k3))

        # Out-of-place _verner_lincomb (all active)
        dy0 = zero(y0); dk1 = zero(k1); dk2 = zero(k2); dk3 = zero(k3)
        res = Enzyme.autodiff(
            Enzyme.Reverse,
            (y0, dt, k1, k2, k3, cs) -> dot(W1, _verner_lincomb(y0, dt, (k1, k2, k3), cs)),
            Active,
            Duplicated(y0, dy0), Active(dt),
            Duplicated(k1, dk1), Duplicated(k2, dk2), Duplicated(k3, dk3),
            Active(cs)
        )
        @test dy0 ≈ W1
        @test dk1 ≈ (dt * cs[1]) .* W1
        @test dk2 ≈ (dt * cs[2]) .* W1
        @test dk3 ≈ (dt * cs[3]) .* W1
        @test res[1][2] ≈ dot(W1, cs[1] .* k1 .+ cs[2] .* k2 .+ cs[3] .* k3)
        @test collect(res[1][6]) ≈ [dt * dot(W1, k1), dt * dot(W1, k2), dt * dot(W1, k3)]

        # In-place _verner_lincomb! (distinct out and out === y0, plus Const subsets)
        dy0_i = zero(y0); dk1_i = zero(k1); dk2_i = zero(k2); dk3_i = zero(k3)
        res_i = Enzyme.autodiff(
            Enzyme.Reverse,
            (y0, dt, k1, k2, k3, cs) -> begin
                out = similar(y0)
                _verner_lincomb!(out, y0, dt, (k1, k2, k3), cs)
                return dot(W1, out)
            end,
            Active,
            Duplicated(y0, dy0_i), Active(dt),
            Duplicated(k1, dk1_i), Duplicated(k2, dk2_i), Duplicated(k3, dk3_i),
            Active(cs)
        )
        @test dy0_i ≈ dy0
        @test dk1_i ≈ dk1
        @test dk2_i ≈ dk2
        @test dk3_i ≈ dk3
        @test res_i[1][2] ≈ res[1][2]
        @test collect(res_i[1][6]) ≈ collect(res[1][6])

        # out === y0 aliasing
        y0_a = copy(y0); dy0_a = zero(y0)
        dk1_a = zero(k1); dk2_a = zero(k2); dk3_a = zero(k3)
        res_a = Enzyme.autodiff(
            Enzyme.Reverse,
            (y0, dt, k1, k2, k3, cs) -> begin
                _verner_lincomb!(y0, y0, dt, (k1, k2, k3), cs)
                return dot(W1, y0)
            end,
            Active,
            Duplicated(y0_a, dy0_a), Active(dt),
            Duplicated(k1, dk1_a), Duplicated(k2, dk2_a), Duplicated(k3, dk3_a),
            Const(cs)
        )
        @test dy0_a ≈ dy0
        @test dk1_a ≈ dk1
        @test dk2_a ≈ dk2
        @test dk3_a ≈ dk3
        @test res_a[1][2] ≈ res[1][2]

        # _verner_scaled_lincomb and _verner_scaled_lincomb! (with Real scale and scale === nothing)
        for scale_arg in (Active(dt), Const(nothing))
            sval = scale_arg isa Active ? dt : 1.0
            dka = zero(k1); dkb = zero(k2); dkc = zero(k3)
            rs = Enzyme.autodiff(
                Enzyme.Reverse,
                (s, k1, k2, k3, cs) -> dot(W1, _verner_scaled_lincomb(s, (k1, k2, k3), cs)),
                Active, scale_arg,
                Duplicated(k1, dka), Duplicated(k2, dkb), Duplicated(k3, dkc),
                Active(cs)
            )
            @test dka ≈ (sval * cs[1]) .* W1
            @test dkb ≈ (sval * cs[2]) .* W1
            @test dkc ≈ (sval * cs[3]) .* W1
            if scale_arg isa Active
                @test rs[1][1] ≈ dot(W1, cs[1] .* k1 .+ cs[2] .* k2 .+ cs[3] .* k3)
            end
            @test collect(rs[1][5]) ≈ [sval * dot(W1, k1), sval * dot(W1, k2), sval * dot(W1, k3)]

            dka2 = zero(k1); dkb2 = zero(k2); dkc2 = zero(k3)
            rs2 = Enzyme.autodiff(
                Enzyme.Reverse,
                (s, k1, k2, k3, cs) -> begin
                    out = similar(k1)
                    _verner_scaled_lincomb!(out, s, (k1, k2, k3), cs)
                    return dot(W1, out)
                end,
                Active, scale_arg,
                Duplicated(k1, dka2), Duplicated(k2, dkb2), Duplicated(k3, dkc2),
                Active(cs)
            )
            @test dka2 ≈ dka
            @test dkb2 ≈ dkb
            @test dkc2 ≈ dkc
            @test collect(rs2[1][5]) ≈ collect(rs[1][5])
        end
    end

    @testset "Forward and BatchForward rules" begin
        dy0 = [0.1, -0.2, 0.3]; dk1 = [0.4, 0.5, -0.6]
        dk2 = [-0.1, 0.2, 0.3]; dk3 = [0.7, -0.8, 0.9]
        ddt = 0.15; dcs = (0.05, -0.07, 0.11)

        expected_val = y0 .+ dt .* (cs[1] .* k1 .+ cs[2] .* k2 .+ cs[3] .* k3)
        expected_d = dy0 .+ ddt .* (cs[1] .* k1 .+ cs[2] .* k2 .+ cs[3] .* k3) .+
            dt .* (
            cs[1] .* dk1 .+ cs[2] .* dk2 .+ cs[3] .* dk3 .+
                dcs[1] .* k1 .+ dcs[2] .* k2 .+ dcs[3] .* k3
        )

        f_oop(y0, dt, k1, k2, k3, cs) = _verner_lincomb(y0, dt, (k1, k2, k3), cs)
        dval, val = Enzyme.autodiff(
            Enzyme.ForwardWithPrimal, f_oop, Duplicated,
            Duplicated(y0, dy0), Duplicated(dt, ddt),
            Duplicated(k1, dk1), Duplicated(k2, dk2), Duplicated(k3, dk3),
            Duplicated(cs, dcs)
        )
        @test val ≈ expected_val
        @test dval ≈ expected_d

        out = zeros(3); dout = zeros(3)
        Enzyme.autodiff(
            Enzyme.Forward,
            (out, y0, dt, k1, k2, k3, cs) -> _verner_lincomb!(out, y0, dt, (k1, k2, k3), cs),
            Const, Duplicated(out, dout), Duplicated(y0, dy0), Duplicated(dt, ddt),
            Duplicated(k1, dk1), Duplicated(k2, dk2), Duplicated(k3, dk3),
            Duplicated(cs, dcs)
        )
        @test out ≈ expected_val
        @test dout ≈ expected_d

        out_a = copy(y0); dout_a = copy(dy0)
        Enzyme.autodiff(
            Enzyme.Forward,
            (y0, dt, k1, k2, k3, cs) -> _verner_lincomb!(y0, y0, dt, (k1, k2, k3), cs),
            Const, Duplicated(out_a, dout_a), Duplicated(dt, ddt),
            Duplicated(k1, dk1), Duplicated(k2, dk2), Duplicated(k3, dk3),
            Duplicated(cs, dcs)
        )
        @test out_a ≈ expected_val
        @test dout_a ≈ expected_d

        dy0_2 = [-0.3, 0.4, -0.5]; dk1_2 = [-0.2, 0.1, 0.3]
        dk2_2 = [0.6, -0.4, 0.2]; dk3_2 = [-0.1, 0.5, -0.7]
        ddt_2 = -0.2; dcs_2 = (-0.03, 0.09, -0.04)
        expected_d2 = dy0_2 .+ ddt_2 .* (cs[1] .* k1 .+ cs[2] .* k2 .+ cs[3] .* k3) .+
            dt .* (
            cs[1] .* dk1_2 .+ cs[2] .* dk2_2 .+ cs[3] .* dk3_2 .+
                dcs_2[1] .* k1 .+ dcs_2[2] .* k2 .+ dcs_2[3] .* k3
        )
        bdval, bval = Enzyme.autodiff(
            Enzyme.ForwardWithPrimal, f_oop, BatchDuplicated,
            BatchDuplicated(y0, (dy0, dy0_2)), BatchDuplicated(dt, (ddt, ddt_2)),
            BatchDuplicated(k1, (dk1, dk1_2)), BatchDuplicated(k2, (dk2, dk2_2)),
            BatchDuplicated(k3, (dk3, dk3_2)), BatchDuplicated(cs, (dcs, dcs_2))
        )
        @test bval ≈ expected_val
        @test bdval[1] ≈ expected_d
        @test bdval[2] ≈ expected_d2

        f_slc(s, k1, k2, k3, cs) = _verner_scaled_lincomb(s, (k1, k2, k3), cs)
        dsv, sv = Enzyme.autodiff(
            Enzyme.ForwardWithPrimal, f_slc, Duplicated,
            Duplicated(dt, ddt), Duplicated(k1, dk1), Duplicated(k2, dk2),
            Duplicated(k3, dk3), Duplicated(cs, dcs)
        )
        @test sv ≈ dt .* (cs[1] .* k1 .+ cs[2] .* k2 .+ cs[3] .* k3)
        @test dsv ≈ ddt .* (cs[1] .* k1 .+ cs[2] .* k2 .+ cs[3] .* k3) .+
            dt .* (
            cs[1] .* dk1 .+ cs[2] .* dk2 .+ cs[3] .* dk3 .+
                dcs[1] .* k1 .+ dcs[2] .* k2 .+ dcs[3] .* k3
        )

        dsv0, sv0 = Enzyme.autodiff(
            Enzyme.ForwardWithPrimal, f_slc, Duplicated,
            Const(nothing), Duplicated(k1, dk1), Duplicated(k2, dk2),
            Duplicated(k3, dk3), Duplicated(cs, dcs)
        )
        @test sv0 ≈ cs[1] .* k1 .+ cs[2] .* k2 .+ cs[3] .* k3
        @test dsv0 ≈ cs[1] .* dk1 .+ cs[2] .* dk2 .+ cs[3] .* dk3 .+
            dcs[1] .* k1 .+ dcs[2] .* k2 .+ dcs[3] .* k3

        out_s = zeros(3); dout_s = zeros(3)
        Enzyme.autodiff(
            Enzyme.Forward,
            (out, s, k1, k2, k3, cs) -> _verner_scaled_lincomb!(out, s, (k1, k2, k3), cs),
            Const, Duplicated(out_s, dout_s), Duplicated(dt, ddt),
            Duplicated(k1, dk1), Duplicated(k2, dk2), Duplicated(k3, dk3),
            Duplicated(cs, dcs)
        )
        @test out_s ≈ sv
        @test dout_s ≈ dsv
    end

    @testset "BatchReverse rules" begin
        jac_oop = Enzyme.jacobian(
            Enzyme.Reverse,
            (y0, dt, k1, k2, k3, cs) -> begin
                v = _verner_lincomb(y0, dt, (k1, k2, k3), cs)
                return [dot(W1, v), dot(W2, v)]
            end,
            y0, dt, k1, k2, k3, cs
        )
        jac_iip = Enzyme.jacobian(
            Enzyme.Reverse,
            (y0, dt, k1, k2, k3, cs) -> begin
                out = similar(y0)
                _verner_lincomb!(out, y0, dt, (k1, k2, k3), cs)
                return [dot(W1, out), dot(W2, out)]
            end,
            y0, dt, k1, k2, k3, cs
        )
        for i in 1:5
            @test jac_iip[i] ≈ jac_oop[i]
        end
        for lane in 1:2
            @test collect(jac_iip[6][lane]) ≈ collect(jac_oop[6][lane])
        end
        for (lane, w) in ((1, W1), (2, W2))
            @test jac_oop[1][lane, :] ≈ w
            @test jac_oop[2][lane] ≈ dot(w, cs[1] .* k1 .+ cs[2] .* k2 .+ cs[3] .* k3)
            @test jac_oop[3][lane, :] ≈ (dt * cs[1]) .* w
            @test jac_oop[4][lane, :] ≈ (dt * cs[2]) .* w
            @test jac_oop[5][lane, :] ≈ (dt * cs[3]) .* w
            @test collect(jac_oop[6][lane]) ≈ [dt * dot(w, k1), dt * dot(w, k2), dt * dot(w, k3)]
        end

        jac_soop = Enzyme.jacobian(
            Enzyme.Reverse,
            (s, k1, k2, k3, cs) -> begin
                v = _verner_scaled_lincomb(s, (k1, k2, k3), cs)
                return [dot(W1, v), dot(W2, v)]
            end,
            dt, k1, k2, k3, cs
        )
        jac_siip = Enzyme.jacobian(
            Enzyme.Reverse,
            (s, k1, k2, k3, cs) -> begin
                out = similar(k1)
                _verner_scaled_lincomb!(out, s, (k1, k2, k3), cs)
                return [dot(W1, out), dot(W2, out)]
            end,
            dt, k1, k2, k3, cs
        )
        for i in 1:4
            @test jac_siip[i] ≈ jac_soop[i]
        end
        for lane in 1:2
            @test collect(jac_siip[5][lane]) ≈ collect(jac_soop[5][lane])
        end
    end

    @testset "Direct-AD Vern7 solve (OOP and IIP)" begin
        rhs_oop(u, p, t) = [-p[1] * u[1] + p[2] * u[2], p[1] * u[1] - p[2] * u[2]]
        function rhs_iip!(du, u, p, t)
            @inbounds begin
                du[1] = -p[1] * u[1] + p[2] * u[2]
                du[2] = p[1] * u[1] - p[2] * u[2]
            end
            return nothing
        end

        function loss_oop(u, p)
            prob = ODEProblem{false, SciMLBase.FullSpecialize}(rhs_oop, u, (0.0, 1.0), p)
            sol = solve(
                prob, Vern7();
                abstol = 1.0e-8, reltol = 1.0e-8, saveat = SAVEAT_TS,
                sensealg = DiffEqBase.SensitivityADPassThrough()
            )
            s = zero(eltype(u))
            for v in sol.u
                s += sum(abs2, v)
            end
            return s
        end

        function loss_iip(u, p)
            prob = ODEProblem{true, SciMLBase.FullSpecialize}(rhs_iip!, u, (0.0, 1.0), p)
            sol = solve(
                prob, Vern7();
                abstol = 1.0e-8, reltol = 1.0e-8, saveat = SAVEAT_TS,
                sensealg = DiffEqBase.SensitivityADPassThrough()
            )
            s = zero(eltype(u))
            for v in sol.u
                s += sum(abs2, v)
            end
            return s
        end

        u0 = [1.0, 0.5]
        p0 = [0.3, 0.2]
        mode = Enzyme.set_runtime_activity(Enzyme.Reverse)

        for loss in (loss_oop, loss_iip)
            du = zero(u0)
            dp = zero(p0)
            Enzyme.autodiff(mode, loss, Active, Duplicated(u0, du), Duplicated(p0, dp))
            fd_u = ForwardDiff.gradient(x -> loss(x, p0), u0)
            fd_p = ForwardDiff.gradient(x -> loss(u0, x), p0)
            @test du ≈ fd_u atol = 1.0e-9 rtol = 1.0e-9
            @test dp ≈ fd_p atol = 1.0e-9 rtol = 1.0e-9
        end
    end
end
