function isdtchangeable(
        alg::Union{
            LawsonEuler, NorsettEuler, ETDRK2, ETDRK3, ETDRK4, HochOst4, ETD2, Friedli,
            Krogstad,
        }
    )
    return false
end # due to caching

alg_order(alg::LawsonEuler) = 1
alg_order(alg::NorsettEuler) = 1
alg_order(alg::ETDRK2) = 2
alg_order(alg::ETDRK3) = 3
alg_order(alg::ETDRK4) = 4
alg_order(alg::HochOst4) = 4
alg_order(alg::Friedli) = 4
alg_order(alg::Krogstad) = 4
alg_order(alg::ExpRK6s16) = 6
alg_order(alg::Exp4) = 4
alg_order(alg::EPIRK4s3A) = 4
alg_order(alg::EPIRK4s3B) = 4
alg_order(alg::EPIRK5s3) = 5
alg_order(alg::EPIRK5P1) = 5
alg_order(alg::EPIRK5P2) = 5
alg_order(alg::EXPRB53s3) = 5
alg_order(alg::ETD2) = 2
alg_order(alg::ERK32ZB) = 3
alg_order(alg::ERK43ZB) = 4
alg_order(alg::Exprb32) = 3
alg_order(alg::Exprb43) = 4

alg_adaptive_order(alg::ERK32ZB) = 2
alg_adaptive_order(alg::ERK43ZB) = 3
alg_adaptive_order(alg::Exprb32) = 2
alg_adaptive_order(alg::Exprb43) = 4

_auto_krylov(f) = true
function _auto_krylov(f::SplitFunction)
    A = f.f1.f
    isconstant(A) || throw(ArgumentError("krylov = :auto requires a constant split operator"))
    return size(A) != () && !has_concretization(A)
end

for Alg in (LawsonEuler, NorsettEuler, ETDRK2, ETDRK3, ETDRK4, HochOst4, Friedli, Krogstad)
    @eval function DiffEqBase.prepare_alg(
            alg::$Alg{S, AD, CJ, Val{:auto}}, u0::AbstractArray, p, prob
        ) where {S, AD, CJ}
        krylov = _auto_krylov(prob.f)
        if krylov && !(u0 isa AbstractVector)
            throw(ArgumentError("krylov = :auto requires a vector state when selecting Krylov"))
        end
        resolved = SciMLBase.remake(alg; krylov)
        return DiffEqBase.prepare_alg(resolved, u0, p, prob)
    end

    @eval function DiffEqBase.prepare_alg(
            alg::$Alg{S, AD, CJ, Val{:auto}}, u0::Number, p, prob
        ) where {S, AD, CJ}
        f = prob.f
        if !(f isa SplitFunction && size(f.f1.f) == ())
            throw(ArgumentError("krylov = :auto with a scalar state requires a split problem with a scalar linear operator"))
        end
        return SciMLBase.remake(alg; krylov = _auto_krylov(f))
    end
end

function DiffEqBase.prepare_alg(
        alg::ETD2,
        u0::AbstractArray,
        p, prob
    )
    return alg
end

fsal_typeof(alg::ETD2, rate_prototype) = ETD2Fsal{typeof(rate_prototype)}

ismultistep(alg::ETD2) = true
