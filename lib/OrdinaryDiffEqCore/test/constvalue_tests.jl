using OrdinaryDiffEqCore
using SciMLBase
using Test

# A wrapper whose `SciMLBase.value` strips only one layer, for types and values
struct OneLayerWrap{T <: Real} <: Real
    x::T
end
SciMLBase.value(w::OneLayerWrap) = w.x
SciMLBase.value(::Type{OneLayerWrap{T}}) where {T} = T

@testset "constvalue strips nested one-layer wrappers" begin
    for B in (Float32, Float64)
        w2 = OneLayerWrap(OneLayerWrap(one(B)))
        w3 = OneLayerWrap(w2)
        for x in (w3, complex(w2, w2))
            @test OrdinaryDiffEqCore.constvalue(typeof(x)) === B
            @test OrdinaryDiffEqCore.constvalue(x) === one(B)
        end
    end
end
