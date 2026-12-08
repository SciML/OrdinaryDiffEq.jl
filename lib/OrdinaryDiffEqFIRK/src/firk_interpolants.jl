# The interpolants are Lagrange polynomials through (0, 0) and (c[i], k[i + 2]), so
# moving each node value along a line moves the whole polynomial along that line.
function OrdinaryDiffEqCore.dense_endpoint_weights(
        cache::Union{RadauIIA3ConstantCache, RadauIIA3Cache}, k, dt
    )
    (; c1) = cache.tab
    return (zero(c1), zero(c1), c1, one(c1))
end
function OrdinaryDiffEqCore.dense_endpoint_weights(
        cache::Union{RadauIIA5ConstantCache, RadauIIA5Cache}, k, dt
    )
    (; c1, c2) = cache.tab
    return (zero(c1), zero(c1), c1, c2, one(c1))
end
function OrdinaryDiffEqCore.dense_endpoint_weights(
        cache::Union{RadauIIA9ConstantCache, RadauIIA9Cache}, k, dt
    )
    (; c1, c2, c3, c4) = cache.tab
    return (zero(c1), zero(c1), c1, c2, c3, c4, one(c1))
end
function OrdinaryDiffEqCore.dense_endpoint_weights(
        cache::Union{AdaptiveRadauConstantCache, AdaptiveRadauCache}, k, dt
    )
    (; c) = cache.tabs[end]
    return vcat(zeros(eltype(c), 2), c)
end

@muladd function _ode_interpolant(
        Θ, dt, y₀, y₁, k, cache::Union{RadauIIA3ConstantCache, RadauIIA3Cache},
        idxs::Nothing, T::Type{Val{0}}, differential_vars
    )
    (; c1) = cache.tab
    z1 = k[3]
    z2 = k[4]
    #(0,0), (c1, z1), (1,z2)
    l1 = (Θ - 0) * (Θ - 1) / ((c1 - 0) * (c1 - 1))
    l2 = (Θ - 0) * (Θ - c1) / ((1 - 0) * (1 - c1))
    @.. y₀ + z1 * l1 + z2 * l2
end

@muladd function _ode_interpolant!(
        out, Θ, dt, y₀, y₁, k, cache::Union{RadauIIA3ConstantCache, RadauIIA3Cache},
        idxs::Nothing, T::Type{Val{0}}, differential_vars
    )
    (; c1) = cache.tab
    z1 = k[3]
    z2 = k[4]
    #(0,0), (c1, z1), (1,z2)
    l1 = (Θ - 0) * (Θ - 1) / ((c1 - 0) * (c1 - 1))
    l2 = (Θ - 0) * (Θ - c1) / ((1 - 0) * (1 - c1))
    @.. out = y₀ + z1 * l1 + z2 * l2
end

@muladd function _ode_interpolant(
        Θ, dt, y₀, y₁, k, cache::Union{RadauIIA5ConstantCache, RadauIIA5Cache},
        idxs::Nothing, T::Type{Val{0}}, differential_vars
    )
    (; c1, c2) = cache.tab
    z1 = k[3]
    z2 = k[4]
    z3 = k[5]

    l1 = (Θ - 0) * (Θ - c2) * (Θ - 1) / ((c1 - 0) * (c1 - c2) * (c1 - 1))
    l2 = (Θ - 0) * (Θ - c1) * (Θ - 1) / ((c2 - 0) * (c2 - c1) * (c2 - 1))
    l3 = (Θ - 0) * (Θ - c1) * (Θ - c2) / ((1 - 0) * (1 - c1) * (1 - c2))
    #l4 = 0 * (Θ - c1) * (Θ - c2) * (Θ - 1) / ((0 - c1) * (0 - c2) * (0 - 1))
    @.. y₀ + z1 * l1 + z2 * l2 + z3 * l3
end

@muladd function _ode_interpolant!(
        out, Θ, dt, y₀, y₁, k, cache::Union{RadauIIA5ConstantCache, RadauIIA5Cache},
        idxs::Nothing, T::Type{Val{0}}, differential_vars
    )
    (; c1, c2) = cache.tab
    z1 = k[3]
    z2 = k[4]
    z3 = k[5]

    l1 = (Θ - 0) * (Θ - c2) * (Θ - 1) / ((c1 - 0) * (c1 - c2) * (c1 - 1))
    l2 = (Θ - 0) * (Θ - c1) * (Θ - 1) / ((c2 - 0) * (c2 - c1) * (c2 - 1))
    l3 = (Θ - 0) * (Θ - c1) * (Θ - c2) / ((1 - 0) * (1 - c1) * (1 - c2))
    #l4 = 0 * (Θ - c1) * (Θ - c2) * (Θ - 1) / ((0 - c1) * (0 - c2) * (0 - 1))
    @.. out = y₀ + z1 * l1 + z2 * l2 + z3 * l3
end

@muladd function _ode_interpolant(
        Θ, dt, y₀, y₁, k, cache::Union{RadauIIA9ConstantCache, RadauIIA9Cache},
        idxs::Nothing, T::Type{Val{0}}, differential_vars
    )
    (; c1, c2, c3, c4) = cache.tab

    z1 = k[3]
    z2 = k[4]
    z3 = k[5]
    z4 = k[6]
    z5 = k[7]

    l1 = (Θ - 0) * (Θ - c2) * (Θ - c3) * (Θ - c4) * (Θ - 1) / ((c1 - 0) * (c1 - c2) * (c1 - c3) * (c1 - c4) * (c1 - 1))
    l2 = (Θ - 0) * (Θ - c1) * (Θ - c3) * (Θ - c4) * (Θ - 1) / ((c2 - 0) * (c2 - c1) * (c2 - c3) * (c2 - c4) * (c2 - 1))
    l3 = (Θ - 0) * (Θ - c1) * (Θ - c2) * (Θ - c4) * (Θ - 1) / ((c3 - 0) * (c3 - c1) * (c3 - c2) * (c3 - c4) * (c3 - 1))
    l4 = (Θ - 0) * (Θ - c1) * (Θ - c2) * (Θ - c3) * (Θ - 1) / ((c4 - 0) * (c4 - c1) * (c4 - c2) * (c4 - c3) * (c4 - 1))
    l5 = (Θ - 0) * (Θ - c1) * (Θ - c2) * (Θ - c3) * (Θ - c4) / ((1 - 0) * (1 - c1) * (1 - c2) * (1 - c3) * (1 - c4))
    #l6 = 0 * (Θ - c1) * (Θ - c2) * (Θ - c3) * (Θ - c4) * (Θ - 1) / ((0 - c1) * (0 - c2) * (0 - c3) * (0 - c4) * (0 - 1))
    @.. y₀ + z1 * l1 + z2 * l2 + z3 * l3 + z4 * l4 + z5 * l5

end

@muladd function _ode_interpolant!(
        out, Θ, dt, y₀, y₁, k, cache::Union{RadauIIA9ConstantCache, RadauIIA9Cache},
        idxs::Nothing, T::Type{Val{0}}, differential_vars
    )
    (; c1, c2, c3, c4) = cache.tab

    z1 = k[3]
    z2 = k[4]
    z3 = k[5]
    z4 = k[6]
    z5 = k[7]

    l1 = (Θ - 0) * (Θ - c2) * (Θ - c3) * (Θ - c4) * (Θ - 1) / ((c1 - 0) * (c1 - c2) * (c1 - c3) * (c1 - c4) * (c1 - 1))
    l2 = (Θ - 0) * (Θ - c1) * (Θ - c3) * (Θ - c4) * (Θ - 1) / ((c2 - 0) * (c2 - c1) * (c2 - c3) * (c2 - c4) * (c2 - 1))
    l3 = (Θ - 0) * (Θ - c1) * (Θ - c2) * (Θ - c4) * (Θ - 1) / ((c3 - 0) * (c3 - c1) * (c3 - c2) * (c3 - c4) * (c3 - 1))
    l4 = (Θ - 0) * (Θ - c1) * (Θ - c2) * (Θ - c3) * (Θ - 1) / ((c4 - 0) * (c4 - c1) * (c4 - c2) * (c4 - c3) * (c4 - 1))
    l5 = (Θ - 0) * (Θ - c1) * (Θ - c2) * (Θ - c3) * (Θ - c4) / ((1 - 0) * (1 - c1) * (1 - c2) * (1 - c3) * (1 - c4))

    @.. out = y₀ + z1 * l1 + z2 * l2 + z3 * l3 + z4 * l4 + z5 * l5

end

@muladd function _ode_interpolant(
        Θ, dt, y₀, y₁, k, cache::Union{AdaptiveRadauConstantCache, AdaptiveRadauCache},
        idxs::Nothing, T::Type{Val{0}}, differential_vars
    )
    (; c) = cache.tabs[end]
    num_stages = length(c)

    for i in 1:num_stages
        tmp = k[i + 2]
        for j in 1:num_stages
            if j != i
                tmp *= (Θ - c[j]) / (c[i] - c[j])
            end
        end
        y₀ = @.. y₀ + tmp * Θ / c[i]
    end
    y₀
end

@muladd function _ode_interpolant!(
        out, Θ, dt, y₀, y₁, k, cache::Union{AdaptiveRadauConstantCache, AdaptiveRadauCache},
        idxs::Nothing, T::Type{Val{0}}, differential_vars
    )
    (; c) = cache.tabs[end]
    num_stages = length(c)

    tmp = similar(out)
    out .= y₀
    for i in 1:num_stages
        tmp .= k[i + 2]
        for j in 1:num_stages
            if j != i
                tmp .*= (Θ - c[j]) / (c[i] - c[j])
            end
        end
        @.. out += tmp * Θ / c[i]
    end
    out
end

function _stage_weight(c, i, θ)
    weight = θ / c[i]
    for j in eachindex(c)
        j != i && (weight *= (θ - c[j]) / (c[i] - c[j]))
    end
    return weight
end
