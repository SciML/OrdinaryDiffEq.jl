function SciMLBase.interp_summary(
        ::Type{cacheType},
        dense::Bool
    ) where {cacheType <: DPRKN6Caches}
    return dense ? "specialized interpolation: 6th order for position and 5th order for velocity" : "1st order linear"
end
