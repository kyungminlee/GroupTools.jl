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

# Base.eltype(::Type{<:AbstractSymmetry}) = error("Not implemented")
# Base.valtype(::Type{<:AbstractSymmetry}) = error("Not implemented")
# Base.valtype(::AbstractSymmetry) = error("Not implemented")

# Base.IteratorSize(::Type{<:AbstractSymmetry}) = error("Not implemented")
# Base.length(x::AbstractSymmetry) = error("Not implemented")
# Base.size(x::AbstractSymmetry) = error("Not implemented")
# Base.keys(x::AbstractSymmetry) = error("Not implemented")
# Base.firstindex(::AbstractSymmetry) = 1
# Base.lastindex(x::AbstractSymmetry) = length(x)

# Base.getindex(x::AbstractSymmetry, i::Integer) = error("Not implemented")
# Base.getindex(x::AbstractSymmetry, i::AbstractVector{<:Integer}) = error("Not implemented")
# Base.getindex(x::AbstractSymmetry, i::AbstractVector{<:Bool}) = error("Not implemented")
# Base.getindex(x::AbstractSymmetry, s::Vararg{Integer}) = error("Not implemented")
# Base.getindex(x::AbstractSymmetry, s::CartesianIndex) = error("Not implemented")
# Base.iterate(x::AbstractSymmetry, i::Integer=1) = error("Not implemented")
# elements(x::AbstractSymmetry) = error("Not implemented")
# elementnames(x::AbstractSymmetry) = error("Not implemented")
# elementname(x::AbstractSymmetry, i) = error("Not implemented")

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
