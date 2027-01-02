function SciMLBase.interp_summary(
        ::Type{cacheType},
        dense::Bool
    ) where {
        cacheType <:
        Union{
            Rosenbrock23ConstantCache,
            Rosenbrock32ConstantCache,
            Rosenbrock23Cache,
            Rosenbrock32Cache,
        },
    }
    return dense ? "specialized 2nd order \"free\" stiffness-aware interpolation" :
        "1st order linear"
end

function SciMLBase.interp_summary(
        ::Type{cacheType},
        dense::Bool
    ) where {
        cacheType <:
        Union{
            HybridExplicitImplicitConstantCache, HybridExplicitImplicitCache,
        },
    }
    return dense ? "specialized 3rd order \"free\" stiffness-aware interpolation" :
        "1st order linear"
end

function SciMLBase.interp_summary(
        ::Type{cacheType},
        dense::Bool
    ) where {
        cacheType <:
        Union{
            RosenbrockCombinedConstantCache,
            RosenbrockCache,
        },
    }
    return dense ? "method-dependent order Rosenbrock interpolation" :
        "1st order linear"
end

function _rosenbrock_interp_order_name(order)
    order == 2 && return "2nd"
    order == 3 && return "3rd"
    order == 4 && return "4th"
    order == 5 && return "5th"
    return string(order)
end

function SciMLBase.interp_summary(
        interp::OrdinaryDiffEqCore.InterpolationData{F, U, T, K, A, cacheType}
    ) where {
        F, U, T, K, A, cacheType <:
        Union{
            RosenbrockCombinedConstantCache,
            RosenbrockCache,
        },
    }
    interp.dense || return "1st order linear"
    cache = interp.cache
    order = _rosenbrock_interp_order_name(cache.dense_output_order)
    cache.interp_order == -1 && return "$order order Hermite"
    return "specialized $order order \"free\" stiffness-aware interpolation"
end
