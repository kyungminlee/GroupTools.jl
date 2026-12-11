export AbstractSymmetry
export elementname
export elementnames

"""
    AbstractSymmetry{O}

Abstract type for a symmetry, i.e. a collection of symmetry operations of type `O`
which forms a group. A concrete subtype is an indexable iterator over its elements, and
implements [`elements`](@ref) and [`group`](@ref).
"""
abstract type AbstractSymmetry{O} end

"""
    elementnames(symmetry::AbstractSymmetry)

Return the names of the elements of `symmetry`, in the same shape as `symmetry`.
"""
elementnames(x::AbstractSymmetry) = string.(x)

"""
    elementname(symmetry::AbstractSymmetry, idx)

Return the name of the element of `symmetry` at index `idx`.
"""
elementname(x::AbstractSymmetry, idx) = string.(x[idx])
