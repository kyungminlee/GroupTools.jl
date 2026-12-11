# Trivial Symmetry Operation
export IdentityOperation

export apply_operation
export isidentity

"""
    IdentityOperation <: AbstractSymmetryOperation

Represents identity operation
"""
struct IdentityOperation <: AbstractSymmetryOperation end

Base.one(x::IdentityOperation) = x
Base.one(::Type{IdentityOperation}) = IdentityOperation()

## properties

## operators
Base.:(==)(::IdentityOperation, ::IdentityOperation) = true
Base.isapprox(::IdentityOperation, ::IdentityOperation; atol::Real=0, rtol::Real=0) = true
Base.:(*)(lhs::IdentityOperation, ::IdentityOperation) = lhs
Base.:(*)(lhs::AbstractSymmetryOperation, ::IdentityOperation) = lhs
Base.:(*)(::IdentityOperation, rhs::AbstractSymmetryOperation) = rhs
Base.:(^)(::IdentityOperation, ::Integer) = IdentityOperation()

Base.inv(::IdentityOperation) = IdentityOperation()

"""
    isidentity(arg::IdentityOperation)

Check whether the argument is an identity. Always `true`.
"""
isidentity(arg::IdentityOperation) = true

## apply is about representation, not group. But identity is special.
"""
    apply_operation(op, target)

Apply the symmetry operation `op` to `target`.

This package defines it only for [`IdentityOperation`](@ref), which returns `target`
unchanged. Packages that define how an operation acts on an object add their own methods.
"""
apply_operation(::IdentityOperation, tgt) = tgt
(symop::IdentityOperation)(tgt) = tgt
