export matrixsymmetry

export elements
export group

_digits(::Type{Float32}) = 24
_digits(::Type{Float64}) = 53

function _default_normalize(::Type{T}) where {T<:AbstractFloat}
    d::Int = _digits(T) ÷ 2
    function normalize(x::T)
        y = round(x; digits=d, base=2)
        return iszero(y) ? zero(T) : y
    end
    return normalize
end

function _default_normalize(::Type{Complex{T}}) where {T<:AbstractFloat}
    d::Int = _digits(T) ÷ 2
    function normalize(x::Complex{T})
        y = round(x; digits=d, base=2)
        ry = iszero(real(y)) ? zero(T) : real(y)
        iy = iszero(imag(y)) ? zero(T) : imag(y)
        return Complex{T}(ry, iy)
    end
    return normalize
end

function _default_normalize(::Type{T}) where {T<:Union{<:Integer, <:Rational, <:Complex{<:Integer}, <:Complex{<:Rational}}}
    normalize(x::T) = x
    return normalize
end

"""
    matrixsymmetry(elements::AbstractVector{<:MatrixOperation}; normalize)
    matrixsymmetry(matrices::AbstractVector{<:AbstractMatrix}; normalize)

Return a [`GenericSymmetry`](@ref) whose elements are the [`MatrixOperation`](@ref)s of the
given matrices. The matrices must be distinct and closed under multiplication.

# Arguments
- `normalize`: function applied to every matrix entry before the matrices are compared.
  The default is the identity for integer and rational entries (real or complex), and
  rounding to half of the significant bits for floating-point entries.
"""
function matrixsymmetry(
    elements::AbstractVector{MatrixOperation{D, S}};
    normalize::Function=_default_normalize(S)
) where {D, S}
    return GenericSymmetry(elements; normalize=(x::MatrixOperation)->MatrixOperation(normalize.(x.matrix)))
end

function matrixsymmetry(
    matrices::AbstractVector{<:AbstractMatrix{S}};
    normalize::Function=_default_normalize(S)
) where {S}
    elements = MatrixOperation.(matrices)
    return GenericSymmetry(elements; normalize=(x::MatrixOperation)->MatrixOperation(normalize.(x.matrix)))
end

function matrixsymmetry(
    matrices::AbstractVector{S};
    normalize::Function=_default_normalize(S)
) where {S}
    elements = MatrixOperation.(matrices)
    return GenericSymmetry(elements; normalize=(x::MatrixOperation)->MatrixOperation(normalize.(x.matrix)))
end
