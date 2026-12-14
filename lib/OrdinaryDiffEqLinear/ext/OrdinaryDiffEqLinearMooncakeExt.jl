module OrdinaryDiffEqLinearMooncakeExt

using OrdinaryDiffEqLinear, Mooncake

Mooncake.@mooncake_overlay function OrdinaryDiffEqLinear._can_reuse_exp_matrix(
        exp_matrix_cache::OrdinaryDiffEqLinear.LinearExponentialMatrixCache, dt, A
    )
    return false
end

end
