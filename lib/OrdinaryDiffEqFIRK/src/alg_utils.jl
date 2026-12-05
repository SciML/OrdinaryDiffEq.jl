qmax_default(alg::Union{RadauIIA3, RadauIIA5, RadauIIA9, AdaptiveRadau}) = 8

alg_order(alg::RadauIIA3) = 3
alg_order(alg::RadauIIA5) = 5
alg_order(alg::RadauIIA9) = 9
alg_order(alg::AdaptiveRadau) = 5 #dummy value

# Keep dt when the controller proposes growing it by at most 20%, so the factored W stays
# valid at the next step (RADAU5's QUOT1/QUOT2 = 1, 1.2).
function default_controller(QT, alg::Union{RadauIIA3, RadauIIA5, RadauIIA9, AdaptiveRadau})
    return PredictiveController(QT, alg; qsteady_min = 5 // 6)
end

# The default `nothing` uses a factored W only at its own dt (`firk_W_fits`).
function get_new_W_γdt_cutoff(alg::Union{RadauIIA3, RadauIIA5, RadauIIA9, AdaptiveRadau})
    return something(alg.new_W_γdt_cutoff, 0 // 1)
end

isfirk(alg::RadauIIA3) = true
isfirk(alg::RadauIIA5) = true
isfirk(alg::RadauIIA9) = true
isfirk(alg::AdaptiveRadau) = true

alg_adaptive_order(alg::RadauIIA3) = 1
alg_adaptive_order(alg::RadauIIA5) = 3
alg_adaptive_order(alg::RadauIIA9) = 5

get_current_alg_order(alg::AdaptiveRadau, cache) = cache.num_stages * 2 - 1
get_current_adaptive_order(alg::AdaptiveRadau, cache) = cache.num_stages
current_num_stages(cache) = cache.num_stages
function current_num_stages(cache::CompositeCache)
    return _eval_index(current_num_stages, cache.caches, cache.current)::Int
end
get_current_alg_order(alg::AdaptiveRadau, cache::CompositeCache) =
    2 * current_num_stages(cache) - 1
get_current_adaptive_order(alg::AdaptiveRadau, cache::CompositeCache) =
    current_num_stages(cache)

function has_stiff_interpolation(::Union{RadauIIA3, RadauIIA5, RadauIIA9, AdaptiveRadau})
    return true
end

qmax_default(alg::GaussLegendre) = 8

alg_order(alg::GaussLegendre) = 2 * alg.num_stages

default_controller(QT, alg::GaussLegendre) = PIController(QT, alg)

isfirk(alg::GaussLegendre) = true

# Embedded error estimate controller using s-1 stages
isadaptive(alg::GaussLegendre) = alg.num_stages >= 2
alg_adaptive_order(alg::GaussLegendre) = alg.num_stages - 1
has_stiff_interpolation(::GaussLegendre) = false

get_current_alg_order(alg::GaussLegendre, cache) = 2 * alg.num_stages
get_current_adaptive_order(alg::GaussLegendre, cache) = alg.num_stages - 1
