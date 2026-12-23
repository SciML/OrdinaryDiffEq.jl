mutable struct ILU0Preconditioner{Tv, Ti <: Integer}
    n::Int
    colptr::Vector{Ti}
    rowval::Vector{Ti}
    nzval::Vector{Tv}
    diag_idx::Vector{Int}
    row_to_pos::Vector{Int}
    src_colptr::Vector{Ti}
    src_rowval::Vector{Ti}
    src_map::Union{Nothing, Vector{Int}}
    has_full_diag::Bool
    valid::Bool
end

Base.size(P::ILU0Preconditioner) = (P.n, P.n)
Base.size(P::ILU0Preconditioner, d::Integer) = d <= 2 ? P.n : 1
Base.eltype(::Type{ILU0Preconditioner{Tv, Ti}}) where {Tv, Ti} = Tv

function _scan_csc_structure(colptr, rowval, n::Int)
    diag_idx = zeros(Int, n)
    has_full_diag = true
    sorted = true
    @inbounds for j in 1:n
        prev = 0
        for p in Int(colptr[j]):(Int(colptr[j + 1]) - 1)
            r = Int(rowval[p])
            if r <= prev
                sorted = false
            end
            prev = r
            if r == j
                diag_idx[j] = p
            end
        end
        if diag_idx[j] == 0
            has_full_diag = false
        end
    end
    return diag_idx, has_full_diag, sorted
end

function build_ilu0_structure(
        colptr::Vector{Ti}, rowval::Vector{Ti}, ::Type{Tv}, n::Int;
        src_colptr::Vector{Ti} = colptr, src_rowval::Vector{Ti} = rowval,
        src_map::Union{Nothing, Vector{Int}} = nothing,
    ) where {Tv, Ti <: Integer}
    diag_idx, has_full_diag, sorted = _scan_csc_structure(colptr, rowval, n)
    return ILU0Preconditioner{Tv, Ti}(
        n, copy(colptr), copy(rowval), Vector{Tv}(undef, length(rowval)),
        diag_idx, zeros(Int, n), copy(src_colptr), copy(src_rowval),
        src_map, has_full_diag && sorted, false,
    )
end

function _build_shifted_ilu0_structure(
        J::SparseMatrixCSC, ::Type{Tv}, ::Type{Ti}
    ) where {Tv, Ti <: Integer}
    n = size(J, 1)
    j_colptr = J.colptr
    j_rowval = rowvals(J)
    src_colptr = Vector{Ti}(j_colptr)
    src_rowval = Vector{Ti}(j_rowval)
    diag_idx, has_full_diag, sorted = _scan_csc_structure(j_colptr, j_rowval, n)
    if has_full_diag || !sorted
        return build_ilu0_structure(
            src_colptr, src_rowval, Tv, n; src_colptr, src_rowval
        )
    end
    missing_diag = count(iszero, diag_idx)
    total_nnz = length(j_rowval) + missing_diag
    new_colptr = Vector{Ti}(undef, n + 1)
    new_rowval = Vector{Ti}(undef, total_nnz)
    src_map = Vector{Int}(undef, length(j_rowval))
    new_colptr[1] = one(Ti)
    out = 1
    @inbounds for j in 1:n
        inserted = diag_idx[j] != 0
        for p in Int(j_colptr[j]):(Int(j_colptr[j + 1]) - 1)
            r = Int(j_rowval[p])
            if !inserted && r > j
                new_rowval[out] = Ti(j)
                out += 1
                inserted = true
            end
            new_rowval[out] = Ti(r)
            src_map[p] = out
            out += 1
        end
        if !inserted
            new_rowval[out] = Ti(j)
            out += 1
        end
        new_colptr[j + 1] = Ti(out)
    end
    return build_ilu0_structure(
        new_colptr, new_rowval, Tv, n; src_colptr, src_rowval, src_map
    )
end

function ilu0_factor!(P::ILU0Preconditioner{Tv}) where {Tv}
    if !P.has_full_diag
        P.valid = false
        return P
    end
    n = P.n
    colptr = P.colptr
    rowval = P.rowval
    nzval = P.nzval
    diag_idx = P.diag_idx
    row_to_pos = P.row_to_pos

    @inbounds for j in 1:n
        cstart = Int(colptr[j])
        cend = Int(colptr[j + 1]) - 1
        d_j = diag_idx[j]
        for p in cstart:cend
            row_to_pos[Int(rowval[p])] = p
        end
        ok = true
        for p in cstart:(d_j - 1)
            k = Int(rowval[p])
            ukj = nzval[p]
            if !isfinite(ukj)
                ok = false
                break
            end
            d_k = diag_idx[k]
            k_end = Int(colptr[k + 1]) - 1
            for q in (d_k + 1):k_end
                pos = row_to_pos[Int(rowval[q])]
                if pos != 0
                    nzval[pos] -= nzval[q] * ukj
                end
            end
        end
        if ok
            ujj = nzval[d_j]
            if iszero(ujj) || !isfinite(ujj)
                ok = false
            else
                inv_ujj = inv(ujj)
                if !isfinite(inv_ujj)
                    ok = false
                else
                    for p in (d_j + 1):cend
                        v = nzval[p] * inv_ujj
                        if !isfinite(v)
                            ok = false
                            break
                        end
                        nzval[p] = v
                    end
                end
            end
        end
        for p in cstart:cend
            row_to_pos[Int(rowval[p])] = 0
        end
        if !ok
            P.valid = false
            return P
        end
    end
    P.valid = true
    return P
end

function ldiv!(y::AbstractVector, P::ILU0Preconditioner, x::AbstractVector)
    if y !== x
        copyto!(y, x)
    end
    P.valid || return y
    n = P.n
    colptr = P.colptr
    rowval = P.rowval
    nzval = P.nzval
    diag_idx = P.diag_idx
    @inbounds for j in 1:n
        yj = y[j]
        for p in (diag_idx[j] + 1):(Int(colptr[j + 1]) - 1)
            y[Int(rowval[p])] -= nzval[p] * yj
        end
    end
    @inbounds for j in n:-1:1
        d = diag_idx[j]
        yj = y[j] / nzval[d]
        y[j] = yj
        for p in Int(colptr[j]):(d - 1)
            y[Int(rowval[p])] -= nzval[p] * yj
        end
    end
    return y
end

ldiv!(P::ILU0Preconditioner, x::AbstractVector) = ldiv!(x, P, x)
Base.:\(P::ILU0Preconditioner, x::AbstractVector) = ldiv!(similar(x), P, x)

mutable struct ILU0Precs{Tv, Ti <: Integer}
    precon::Union{Nothing, ILU0Preconditioner{Tv, Ti}}
end
ILU0Precs{Tv, Ti}() where {Tv, Ti <: Integer} = ILU0Precs{Tv, Ti}(nothing)

function _invalid_precon!(precs::ILU0Precs{Tv, Ti}) where {Tv, Ti <: Integer}
    P = precs.precon
    if P === nothing
        P = ILU0Preconditioner{Tv, Ti}(
            0, Ti[one(Ti)], Ti[], Tv[], Int[], Int[],
            Ti[one(Ti)], Ti[], nothing, false, false,
        )
        precs.precon = P
    else
        P.valid = false
    end
    return P
end

function _fill_from_source!(
        nzval::Vector{Tv}, src_nzval, src_map::Union{Nothing, Vector{Int}}
    ) where {Tv}
    if src_map === nothing
        if eltype(src_nzval) === Tv
            copyto!(nzval, src_nzval)
        else
            @inbounds for k in eachindex(nzval, src_nzval)
                nzval[k] = Tv(SciMLBase.value(src_nzval[k]))
            end
        end
    else
        fill!(nzval, zero(Tv))
        if eltype(src_nzval) === Tv
            @inbounds for k in eachindex(src_map)
                nzval[src_map[k]] = src_nzval[k]
            end
        else
            @inbounds for k in eachindex(src_map)
                nzval[src_map[k]] = Tv(SciMLBase.value(src_nzval[k]))
            end
        end
    end
    return nzval
end

function _factor_csc!(
        precs::ILU0Precs{Tv, Ti}, S::SparseMatrixCSC
    ) where {Tv, Ti <: Integer}
    n = size(S, 1)
    size(S, 2) == n || return _invalid_precon!(precs)
    P = precs.precon
    if P === nothing || P.n != n || P.src_map !== nothing ||
            P.colptr != S.colptr || P.rowval != rowvals(S)
        P = build_ilu0_structure(Vector{Ti}(S.colptr), Vector{Ti}(rowvals(S)), Tv, n)
        precs.precon = P
    end
    _fill_from_source!(P.nzval, nonzeros(S), nothing)
    return ilu0_factor!(P)
end

function (precs::ILU0Precs{Tv, Ti})(A, p) where {Tv, Ti <: Integer}
    if A isa WOperator && A.J isa SparseMatrixCSC && A.mass_matrix isa UniformScaling
        J = A.J
        n = size(J, 1)
        size(J, 2) == n || return _invalid_precon!(precs), I
        raw_shift = -SciMLBase.value(A.mass_matrix.λ) / SciMLBase.value(A.gamma)
        isfinite(raw_shift) || return _invalid_precon!(precs), I
        shift = Tv(raw_shift)
        isfinite(shift) || return _invalid_precon!(precs), I
        P = precs.precon
        need_diag = !iszero(shift)
        if P !== nothing && P.n == n && P.src_colptr == J.colptr &&
                P.src_rowval == rowvals(J) &&
                (P.src_map !== nothing || P.has_full_diag || !need_diag)
            _fill_from_source!(P.nzval, nonzeros(J), P.src_map)
            if P.has_full_diag && need_diag
                @inbounds for j in 1:n
                    P.nzval[P.diag_idx[j]] += shift
                end
            end
            return ilu0_factor!(P), I
        end
        Pnew = if need_diag
            _build_shifted_ilu0_structure(J, Tv, Ti)
        else
            src_colptr = Vector{Ti}(J.colptr)
            src_rowval = Vector{Ti}(rowvals(J))
            build_ilu0_structure(src_colptr, src_rowval, Tv, n; src_colptr, src_rowval)
        end
        _fill_from_source!(Pnew.nzval, nonzeros(J), Pnew.src_map)
        if Pnew.has_full_diag && need_diag
            @inbounds for j in 1:n
                Pnew.nzval[Pnew.diag_idx[j]] += shift
            end
        end
        ilu0_factor!(Pnew)
        precs.precon = Pnew
        return Pnew, I
    end
    if A isa SparseMatrixCSC
        return _factor_csc!(precs, A), I
    end
    S = if A isa Union{Adjoint{<:Any, <:SparseMatrixCSC}, Transpose{<:Any, <:SparseMatrixCSC}}
        SparseMatrixCSC(A)
    elseif A isa WOperator && isconvertible(A)
        convert(AbstractMatrix, A)
    else
        nothing
    end
    if S isa SparseMatrixCSC
        return _factor_csc!(precs, S), I
    end
    return _invalid_precon!(precs), I
end
