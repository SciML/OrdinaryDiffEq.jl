using OrdinaryDiffEqSDIRK
using JET

if VERSION >= v"1.12"
    # One current algorithm per stage count on each of the implicit and split paths.
    const IMPLICIT_STAGE_ALGS = (
        ImplicitEuler(), SDIRK2(), TRBDF2(), Kvaerno3(), Kvaerno4(),
        ESDIRK436L2SA2(), Kvaerno5(), ESDIRK54I8L2SA(), ESDIRK659L2SA(),
    )
    const SPLIT_STAGE_ALGS = (
        IMEXSSP222(), ARS222(), KenCarp3(), ARS443(), KenCarp4(), KenCarp47(), KenCarp5(),
    )
    const STAGE_TABLEAUS = map((IMPLICIT_STAGE_ALGS..., SPLIT_STAGE_ALGS...)) do alg
        OrdinaryDiffEqSDIRK.ESDIRKIMEXTableau(alg, Float64, Float64)
    end

    # A constant tableau lets JET resolve the dependent stage-count guards.
    function step_with_fixed_tableau!(integrator, ::Val{I}) where {I}
        return OrdinaryDiffEqSDIRK._perform_step_oop!(
            integrator, integrator.cache, false, STAGE_TABLEAUS[I]
        )
    end
end

@testset "JET Tests" begin
    if VERSION >= v"1.12"
        # JET 0.12 reports the stage variables of the unrolled out-of-place IMEX step, which are
        # assigned under `s >= n` guards, as possibly undefined. Only those locals are skipped.
        stage_method = which(
            OrdinaryDiffEqSDIRK._perform_step_oop!,
            (Any, Any, Bool, OrdinaryDiffEqSDIRK.ESDIRKIMEXTableau{Float64, Float64, :standard})
        )
        function known(report)
            report isa JET.UndefVarErrorReport && report.maybeundef || return false
            report.var isa Symbol &&
                occursin(r"^(z([2-9]|1[0-2])|k([1-9]|1[0-2])|tmp_est)$", String(report.var)) ||
                return false
            return report.vst[end].linfo.def === stage_method
        end
        result = JET.report_package(
            OrdinaryDiffEqSDIRK; target_modules = (OrdinaryDiffEqSDIRK,), mode = :typo
        )
        @test isempty(filter(!known, JET.get_reports(result)))
        f(u, p, t) = -u
        f_explicit(u, p, t) = u / 2
        implicit_prob = ODEProblem(f, 1.0, (0.0, 0.1))
        split_prob = SplitODEProblem(f, f_explicit, 1.0, (0.0, 0.1))
        @testset "Out-of-place stages for $(nameof(typeof(alg)))" for (i, alg) in pairs((IMPLICIT_STAGE_ALGS..., SPLIT_STAGE_ALGS...))
            prob = i <= length(IMPLICIT_STAGE_ALGS) ? implicit_prob : split_prob
            integrator = init(prob, alg; dt = 0.1)
            @test_call mode = :typo target_modules = (OrdinaryDiffEqSDIRK,) step_with_fixed_tableau!(integrator, Val(i))
        end
        # A real typo in a `_perform_step_oop!` method must still be reported.
        Core.eval(OrdinaryDiffEqSDIRK, :(_perform_step_oop!(::Val{:jet_control}) = reviewer_misspelled_stage))
        control = JET.get_reports(
            JET.report_call(OrdinaryDiffEqSDIRK._perform_step_oop!, (Val{:jet_control},); mode = :typo)
        )
        @test !isempty(control) && !any(known, control)
    else
        test_package(
            OrdinaryDiffEqSDIRK, target_modules = (OrdinaryDiffEqSDIRK,), mode = :typo
        )
    end
end
