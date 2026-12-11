export DirectProductOperation
export isidentity
export directproduct
export ×ˢ

"""
    DirectProductOperation{Ops}

Direct product of symmetry operations.
```math
  g = (g_1, g_2, \\ldots)
```
"""
struct DirectProductOperation{Ops<:Tuple{Vararg{AbstractSymmetryOperation}}}<:AbstractSymmetryOperation
    operations::Ops
    function DirectProductOperation(ops::Vararg{AbstractSymmetryOperation})
        T = typeof(ops)
        return new{T}(ops)
    end
    function DirectProductOperation(ops::T) where {T<:Tuple{Vararg{AbstractSymmetryOperation}}}
        return new{T}(ops)
    end
end

Base.hash(x::P, h::UInt) where {P<:DirectProductOperation} = Base.hash(P, Base.hash(x.operations, h))

Base.:(*)(lhs::P, rhs::P) where {P<:DirectProductOperation} = DirectProductOperation(lhs.operations .* rhs.operations)
Base.:(^)(obj::DirectProductOperation, n::Integer) = DirectProductOperation(obj.operations.^n)
Base.:(==)(lhs::P, rhs::P) where {P<:DirectProductOperation} = all(lhs.operations .== rhs.operations)

Base.inv(obj::DirectProductOperation) = DirectProductOperation(Base.inv.(obj.operations))

function Base.isapprox(lhs::P, rhs::P; atol::Real=0, rtol::Real=Base.rtoldefault(Float64)) where {P<:DirectProductOperation}
    return all(isapprox.(lhs.operations, rhs.operations; atol=atol, rtol=rtol))
end

Base.one(obj::DirectProductOperation) = DirectProductOperation(one.(obj.operations))
Base.isone(obj::DirectProductOperation) = all(isone, obj.operations)
isidentity(obj::DirectProductOperation) = all(isidentity, obj.operations)


"""
    ×ˢ(lhs, rhs)

Direct product. Same as [`directproduct`](@ref).

For two symmetry operations, return a [`DirectProductOperation`](@ref); an argument which
is already a `DirectProductOperation` is flattened. For two vectors of symmetry operations,
return the matrix of all pairwise direct products. For symmetries, return a
[`DirectProductSymmetry`](@ref).
"""
×ˢ(lhs::AbstractSymmetryOperation, rhs::AbstractSymmetryOperation) = DirectProductOperation(lhs, rhs)
×ˢ(lhs::DirectProductOperation, rhs::AbstractSymmetryOperation) = DirectProductOperation(lhs.operations..., rhs)
×ˢ(lhs::AbstractSymmetryOperation, rhs::DirectProductOperation) = DirectProductOperation(lhs, rhs.operations...)
×ˢ(lhs::DirectProductOperation, rhs::DirectProductOperation) = DirectProductOperation(lhs.operations..., rhs.operations...)
function ×ˢ(lhs::AbstractVector{<:AbstractSymmetryOperation}, rhs::AbstractVector{<:AbstractSymmetryOperation})
    return [×ˢ(l, r) for l in lhs, r in rhs]
end

"""
    directproduct(lhs, rhs)
    directproduct(symmetries::AbstractSymmetry...)
    directproduct(groups::FiniteGroup...)

Direct product.

- For two symmetry operations, return a [`DirectProductOperation`](@ref); an argument which
  is already a `DirectProductOperation` is flattened.
- For two vectors of symmetry operations, return the matrix of all pairwise direct products.
- For symmetries, return a [`DirectProductSymmetry`](@ref).
- For finite groups, return the [`FiniteGroup`](@ref) of the direct product, whose elements
  are ordered with the index of the first group changing fastest.
"""
directproduct(lhs::AbstractSymmetryOperation, rhs::AbstractSymmetryOperation) = DirectProductOperation(lhs, rhs)
directproduct(lhs::DirectProductOperation, rhs::AbstractSymmetryOperation) = DirectProductOperation(lhs.operations..., rhs)
directproduct(lhs::AbstractSymmetryOperation, rhs::DirectProductOperation) = DirectProductOperation(lhs, rhs.operations...)
directproduct(lhs::DirectProductOperation, rhs::DirectProductOperation) = DirectProductOperation(lhs.operations..., rhs.operations...)
function directproduct(lhs::AbstractVector{<:AbstractSymmetryOperation}, rhs::AbstractVector{<:AbstractSymmetryOperation})
    return [directproduct(l, r) for l in lhs, r in rhs]
end
