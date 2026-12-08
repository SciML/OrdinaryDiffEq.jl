using OrdinaryDiffEqCore
using SciMLBase
using Test

struct DummyUpRevAlg <: OrdinaryDiffEqCore.OrdinaryDiffEqAlgorithm end

mutable struct DummyUpRevCache <: OrdinaryDiffEqCore.OrdinaryDiffEqMutableCache
    custom_uprev_calls::Int
end

function OrdinaryDiffEqCore.alg_cache(
        ::DummyUpRevAlg, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2,
        f, t, dt, reltol, p, calck, ::Val{true}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    return DummyUpRevCache(0)
end

OrdinaryDiffEqCore.alg_order(::DummyUpRevAlg) = 1
OrdinaryDiffEqCore.isfsal(::DummyUpRevAlg) = false
OrdinaryDiffEqCore.get_fsalfirstlast(::DummyUpRevCache, u) = (zero(u), zero(u))
SciMLBase.full_cache(::DummyUpRevCache) = ()
OrdinaryDiffEqCore.initialize!(integ, cache::DummyUpRevCache) = nothing
function OrdinaryDiffEqCore.perform_step!(integ, cache::DummyUpRevCache, repeat_step = false)
    integ.u .+= 1
    return nothing
end

function OrdinaryDiffEqCore.update_uprev!(
        integ::OrdinaryDiffEqCore.ODEIntegrator{<:DummyUpRevAlg}
    )
    integ.cache.custom_uprev_calls += 1
    return invoke(OrdinaryDiffEqCore.update_uprev!, Tuple{Any}, integ)
end

@testset "apply_step! dispatches to 1-arg update_uprev! extensions (#5237)" begin
    prob = ODEProblem((du, u, p, t) -> (du .= 1), [0.0], (0.0, 1.0))
    integ = init(prob, DummyUpRevAlg(); dt = 0.5, adaptive = false)
    integ.cache.custom_uprev_calls = 0

    step!(integ)

    @test integ.cache.custom_uprev_calls == 1
    @test integ.uprev == [1.0]
end
