module DiffEqBaseDynamicQuantitiesExt

import DiffEqBase
import DynamicQuantities: DynamicQuantities, AbstractQuantity, AbstractRealQuantity,
    UnionAbstractQuantity, ustrip
import LinearAlgebra: LinearAlgebra, lu
import DiffEqBase: default_factorize

@inline DiffEqBase.ODE_DEFAULT_NORM(u::UnionAbstractQuantity, t) = abs(ustrip(u))
@inline function DiffEqBase.UNITLESS_ABS2(x::UnionAbstractQuantity)
    return real(abs2(ustrip(x)))
end

DiffEqBase.stripunits(x::UnionAbstractQuantity) = ustrip(x)

@static if pkgversion(DynamicQuantities) < v"1.12.0"
    import RecursiveArrayTools: recursive_unitless_bottom_eltype, recursive_unitless_eltype
    import SciMLBase: value

    value(q::UnionAbstractQuantity) = value(ustrip(q))
    value(::Type{<:UnionAbstractQuantity{T}}) where {T} = value(T)

    recursive_unitless_bottom_eltype(::Type{<:UnionAbstractQuantity{T}}) where {T} = recursive_unitless_bottom_eltype(T)
    recursive_unitless_eltype(::Type{<:UnionAbstractQuantity{T}}) where {T} = recursive_unitless_eltype(T)
end

@static if pkgversion(DynamicQuantities) < v"1.12.1"
    # Fast-math division attempts to promote a quantity and its measurement tolerance.
    @inline function DiffEqBase.calculate_residuals(
            err::Union{AbstractQuantity, AbstractRealQuantity},
            u0::Number, u1::Number, abstol, reltol, internalnorm, t
        )
        return err / (abstol + max(internalnorm(u0, t), internalnorm(u1, t)) * reltol)
    end
end

DiffEqBase._rate_prototype(u, t::UnionAbstractQuantity, onet) = u / oneunit(t)
DiffEqBase.timedepentdtmin(t::UnionAbstractQuantity, dtmin) =
    abs(ustrip(dtmin / oneunit(t)) * oneunit(t))

# Rosenbrock/SDIRK solvers form W/J matrices with Quantity eltype. Factorize/solve in
# value-space (Float64), but return solutions with the RHS units.
struct DQUnitlessLU{F, UT}
    F::F
    ut::UT
end

@inline function _infer_ut(A::AbstractMatrix{<:UnionAbstractQuantity})
    @inbounds for a in A
        va = ustrip(a)
        if !iszero(va)
            return oneunit(inv(a))
        end
    end
    return oneunit(1.0)
end

function default_factorize(A::AbstractMatrix{<:UnionAbstractQuantity})
    isempty(A) && return DQUnitlessLU(
        lu(Matrix{Float64}(undef, 0, 0); check = false),
        oneunit(1.0),
    )
    ut = _infer_ut(A)
    return DQUnitlessLU(lu(ustrip.(A); check = false), ut)
end

function LinearAlgebra.ldiv!(
        x::AbstractVector{<:UnionAbstractQuantity},
        W::DQUnitlessLU,
        b::AbstractVector{<:UnionAbstractQuantity},
    )
    vb = ustrip.(b)
    vx = similar(vb)
    LinearAlgebra.ldiv!(vx, W.F, vb)
    @inbounds for i in eachindex(x)
        x[i] = vx[i] * (oneunit(b[i]) * W.ut)
    end
    return x
end

function Base.:(\)(W::DQUnitlessLU, b::AbstractVector{<:UnionAbstractQuantity})
    vb = ustrip.(b)
    vx = W.F \ vb
    out = similar(b)
    @inbounds for i in eachindex(out)
        out[i] = vx[i] * (oneunit(b[i]) * W.ut)
    end
    return out
end

end
