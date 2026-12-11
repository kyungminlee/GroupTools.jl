using Test
using GroupTools

using Combinatorics
using LinearAlgebra

@testset "Group" begin
    @testset "Exceptions" begin
        @test_throws ArgumentError FiniteGroup([1 1; 1 2])
        @test_throws ArgumentError FiniteGroup([1 2 3; 2 1 1; 3 1 1])
        @test_throws ArgumentError FiniteGroup([2 3; 3 2])

        # Right Bol Loop 8.1.4.0 of order 8
        # http://ericmoorhouse.org/pub/bol/htmlfiles8/8_1_4_0.html
        @test_throws ArgumentError FiniteGroup([
            1 2 3 4 5 6 7 8;
            2 8 6 1 7 3 5 4;
            3 7 8 6 1 4 2 5;
            4 1 7 8 6 5 3 2;
            5 6 1 7 8 2 4 3;
            6 3 4 5 2 8 1 7;
            7 5 2 3 4 1 8 6;
            8 4 5 2 3 7 6 1;
        ])
    end

    @testset "iterator" begin
        G = FiniteGroup([
            1 2 3 4 5 6;
            2 3 1 6 4 5;
            3 1 2 5 6 4;
            4 5 6 1 2 3;
            5 6 4 3 1 2;
            6 4 5 2 3 1;
        ])
        @test eltype(G) == Int
        @test eltype(typeof(G)) == Int
        @test valtype(G) == Int
        @test valtype(typeof(G)) == Int
        @test length(G) == 6
        @test keys(G) == 1:6
        @test collect(G) == [1,2,3,4,5,6]
        @test G[3] == 3
        @test_throws BoundsError G[10]
        @test G[2:end] == 2:6
        @test G[:] == 1:6
        @test first(G) == 1
        @test last(G) == 6
        @test firstindex(G) == 1
        @test lastindex(G) == 6
    end

    @testset "FiniteGroup-Abelian" begin
        @test_throws ArgumentError FiniteGroup([1 1 1; 1 1 1])
        @test_throws ArgumentError FiniteGroup([1 1 1; 1 1 1; 1 1 1])

        # Example: Z₃
        mtab = [
            1 2 3;
            2 3 1;
            3 1 2;
        ]
        group = FiniteGroup(mtab)

        @test group_order(group) == 3
        @test group_order(group, 1) == 1
        @test group_order(group, 2) == 3
        @test group_order(group, 3) == 3
        @test group_order(group, [1,2,3]) == [1,3,3]
        @test period_length(group, 1) == 1
        @test period_length(group, 2) == 3
        @test period_length(group, 3) == 3
        @test period_length(group, [1,2,3]) == [1,3,3]
        @test isabelian(group)
        @test group_multiplication_table(group) == mtab
        @test element(group, 2) == 2
        @test element(group, 1:2) == 1:2
        @test elements(group) == 1:3
        @test element_name(group, 2) == "2"
        @test element_name(group, 1:2) == ["1", "2"]
        @test element_names(group) == ["1", "2", "3"]
        @test_throws BoundsError element(group, 5)
        @test_throws BoundsError element_name(group, 5)

        gp = group_product(group)
        for i in 1:3, j in 1:3
            @test group_product(group, i, j) == mtab[i, j]
            @test gp(i, j) == mtab[i, j]
        end
        @test gp(2, BitSet([1,2])) == BitSet([2,3])
        @test gp(BitSet([1,2]), 2) == BitSet([2,3])
        @test gp(BitSet([1,2]), BitSet([1,2])) == BitSet([1,2,3])

        @test group_product(group, 2, BitSet([1,2])) == BitSet([2,3])
        @test group_product(group, BitSet([1,2]), 2) == BitSet([2,3])
        @test group_product(group, BitSet([1,2]), BitSet([1,2])) == BitSet([1,2,3])

        @test gp(2, BitSet([1,2])) == BitSet([2,3])
        @test gp(BitSet([1,2]), 2) == BitSet([2,3])
        @test gp(BitSet([1,2]), BitSet([1,2])) == BitSet([1,2,3])

        @test group_inverse(group, 1) == 1
        @test group_inverse(group, 2) == 3
        @test group_inverse(group, 3) == 2
        @test group_inverse(group, [1,2]) == [1,3]

        ginv = group_inverse(group)
        @test ginv(1) == 1
        @test ginv(2) == 3
        @test ginv(3) == 2
        @test ginv([1,2]) == [1,3]

        @test generate_subgroup(group, 1) == BitSet([1])
        @test generate_subgroup(group, 2) == BitSet([1,2,3])
        @test generate_subgroup(group, [1,2]) == BitSet([1,2,3])

        @test issubgroup(Set([1]), group)
        @test !issubgroup(Set([1,2]), group)
        @test minimal_generating_set(group) == [2]

        @test generate_multiplication_table([[1 0; 0 1], [1 0; 0 -1]]) == [1 2; 2 1]
        @test_throws ArgumentError generate_multiplication_table([[1 0; 0 1], [1 0; 0 1]]) # duplicate
        @test_throws KeyError generate_multiplication_table([[1 0; 0 1], [0 -1; 1 -1]]) # not closed

        @test ishomomorphic(1:3, group; product=gp)
        @test !ishomomorphic(1:2, group; product=gp)
    end

    @testset "FiniteGroup-Nonabelian" begin
        # C3v, 1=I, 2=C3, 4=σᵥₐ (non-abelian)
        group = FiniteGroup([
            1 2 3 4 5 6;
            2 3 1 6 4 5;
            3 1 2 5 6 4;
            4 5 6 1 2 3;
            5 6 4 3 1 2;
            6 4 5 2 3 1;
        ])

        @testset "generators" begin
            generators = minimal_generating_set(group)
            @test generators == [2, 4]
            @test generate_subgroup(group, generators) == BitSet(1:6) # completely generates
        end

        @testset "conjugacy classes" begin
            @test group.conjugacy_classes == [[1], [2,3], [4,5,6]]
            @test issubgroup(Set([1]), group)
            @test !issubgroup(Set([2,3]), group)

            @test issubgroup(Set([1,2,3]), group)
            @test isnormalsubgroup(Set([1,2,3]), group)
            @test issubgroup(Set([1,4]), group)
            @test !isnormalsubgroup(Set([1,4]), group)

            @test issubgroup([1], group)
            @test !issubgroup([2,3], group)

            @test issubgroup([1,2,3], group)
            @test isnormalsubgroup([1,2,3], group)
            @test issubgroup([1,4], group)
            @test !isnormalsubgroup([1,4], group)
        end

        @testset "group isomorphism" begin
            ϕ = [1, 3, 4, 5, 2, 6] # group isomorphism
            mtab1 = group_multiplication_table(group)
            mtab2 = zeros(Int, (6,6))
            for x in 1:6, y in 1:6
                # ϕ(x)⋅ϕ(y) = ϕ(x⋅y)
                mtab2[ϕ[x], ϕ[y]] = ϕ[mtab1[x,y]]
            end
            group2 = FiniteGroup(mtab2)

            # ϕ: group  →  group2
            #       x   ↦  ϕ(x)
            ϕ2 = group_isomorphism(group, group2)
            mtab3 = zeros(Int, (6,6))
            for x in 1:6, y in 1:6
                # ϕ(x)⋅ϕ(y) = ϕ(x⋅y)
                mtab3[ϕ2[x], ϕ2[y]] = ϕ2[mtab1[x,y]]
            end
            @test !isnothing(group_isomorphism(group2, FiniteGroup(mtab3)))  # ϕ and ϕ2 are equivalent

            for ϕ in permutations(2:6)
                ϕ = vcat([1], ϕ)
                mtab1 = group_multiplication_table(group)
                mtab2 = zeros(Int, (6,6))
                for x in 1:6, y in 1:6
                    # ϕ(x)⋅ϕ(y) = ϕ(x⋅y)
                    mtab2[ϕ[x], ϕ[y]] = ϕ[mtab1[x,y]]
                end
                group2 = FiniteGroup(mtab2)
                @test !isnothing(group_isomorphism(group, group2))
            end
        end
    end

    @testset "minimal_generating_set" begin
        # m-3m, 6/mmm, 432 and 6
        generators_list = [
            [[0 -1 0; 1 0 0; 0 0 1], [0 0 1; 1 0 0; 0 1 0], [-1 0 0; 0 -1 0; 0 0 -1]],
            [[1 -1 0; 1 0 0; 0 0 1], [0 1 0; 1 0 0; 0 0 1], [-1 0 0; 0 -1 0; 0 0 -1]],
            [[0 -1 0; 1 0 0; 0 0 1], [0 0 1; 1 0 0; 0 1 0]],
            [[1 -1 0; 1 0 0; 0 0 1]],
        ]
        for generators in generators_list
            group = FiniteGroup(generate_multiplication_table(generate_group_elements(generators)))
            mgs = minimal_generating_set(group)
            @test length(mgs) <= length(generators)
            @test generate_subgroup(group, mgs) == BitSet(1:group_order(group))
        end
    end

    @testset "group isomorphism" begin
        # 4
        group1 = FiniteGroup([
            1 2 3 4;
            2 1 4 3;
            3 4 2 1;
            4 3 1 2;
        ])
        @test group1 == FiniteGroup([
            1 2 3 4;
            2 1 4 3;
            3 4 2 1;
            4 3 1 2;
        ])
        group1p= FiniteGroup([
            1 2 3 4;
            2 3 4 1;
            3 4 1 2;
            4 1 2 3;
        ])
        @test !isnothing(group_isomorphism(group1, group1p))
        @test group1 != group1p
        # 2/m
        group2 = FiniteGroup([
            1 2 3 4;
            2 1 4 3;
            3 4 1 2;
            4 3 2 1;
        ])
        @test isnothing(group_isomorphism(group1, group2))
        @test group1 != group2
        @test ishomomorphic(1:4, group1; product=group_product(group1))
        @test !ishomomorphic(1:4, group1; product=group_product(group1p))
        @test !ishomomorphic(1:4, group1; product=group_product(group2))

        let # generate elements of group C₄ with a generator C₄
            m = [0 -1; 1 0]
            element_list = collect(generate_group_elements([m]))
            @test element_list == [[1 0; 0 1], [-1 0; 0 -1], [0 -1; 1 0], [0 1; -1 0]]
            group_generated = FiniteGroup(generate_multiplication_table(element_list))
            @test !isnothing(group_isomorphism(group_generated, group1))
        end
        let
            ∘(x,y) = mod(x+y, 4)
            els = generate_group_elements([1]; product=(∘))
            @test els == [0,2,1,3]
            g = FiniteGroup(generate_multiplication_table(els; product=∘))
            @test !isnothing(group_isomorphism(group1, g))
        end

        @test_throws OverflowError generate_group_elements([1]; product=(+))
    end # @testset "group isomorphism"

    @testset "group isomorphism 2" begin
        # D2h
        group1 = FiniteGroup([
            1 2 3 4 5 6 7 8;
            2 1 4 3 6 5 8 7;
            3 4 1 2 7 8 5 6;
            4 3 2 1 8 7 6 5;
            5 6 7 8 1 2 3 4;
            6 5 8 7 2 1 4 3;
            7 8 5 6 3 4 1 2;
            8 7 6 5 4 3 2 1;
        ])
        group2 = FiniteGroup([
            1 2 3 4 5 6 7 8;
            2 1 4 3 6 5 8 7;
            3 4 2 1 7 8 6 5;
            4 3 1 2 8 7 5 6;
            5 6 7 8 1 2 3 4;
            6 5 8 7 2 1 4 3;
            7 8 6 5 3 4 2 1;
            8 7 5 6 4 3 1 2;
        ])
        @test isnothing(group_isomorphism(group1, group2))
    end

    @testset "group isomorphism 3" begin
        # Z₃ × Z₃ and Z₉ have the same order but are not isomorphic
        make_group(generators, n) = FiniteGroup(generate_multiplication_table(
            generate_group_elements(generators; product=(x, y) -> mod.(x .+ y, n));
            product=(x, y) -> mod.(x .+ y, n)))
        z3z3 = make_group([[1, 0], [0, 1]], 3)
        z9 = make_group([1], 9)
        @test group_order(z3z3) == group_order(z9) == 9
        @test isnothing(group_isomorphism(z3z3, z9))
    end

    @testset "group isomorphism (multiplication table)" begin
        # ϕ: group1 → group2 is an isomorphism
        function isisomorphism(ϕ::AbstractVector{<:Integer}, group1::FiniteGroup, group2::FiniteGroup)
            n = group_order(group1)
            n == group_order(group2) || return false
            sort(ϕ) == 1:n || return false
            mtab1 = group_multiplication_table(group1)
            mtab2 = group_multiplication_table(group2)
            return all(ϕ[mtab1[x, y]] == mtab2[ϕ[x], ϕ[y]] for x in 1:n, y in 1:n)
        end

        # relabel the elements of group by the permutation p (p[1] == 1)
        function relabel(group::FiniteGroup, p::AbstractVector{<:Integer})
            n = group_order(group)
            mtab1 = group_multiplication_table(group)
            mtab2 = zeros(Int, (n, n))
            for x in 1:n, y in 1:n
                mtab2[p[x], p[y]] = p[mtab1[x, y]]
            end
            return FiniteGroup(mtab2)
        end

        make_group(generators; kwargs...) = FiniteGroup(
            generate_multiplication_table(generate_group_elements(generators; kwargs...); kwargs...)
        )

        cyclic(n) = make_group([1]; product=(x, y) -> mod(x + y, n))
        klein = make_group([[-1 0; 0 1], [1 0; 0 -1]])
        dihedral6 = make_group([[0 -1; 1 -1], [0 1; 1 0]])
        dihedral8 = make_group([[0 -1; 1 0], [1 0; 0 -1]])
        quaternion = make_group([[im 0; 0 -im], [0 1; -1 0]])

        @test group_order(klein) == 4
        @test group_order(dihedral6) == 6
        @test group_order(dihedral8) == 8
        @test group_order(quaternion) == 8

        named_groups = [
            ("Z1", FiniteGroup(ones(Int, (1, 1)))), ("Z2", cyclic(2)), ("Z3", cyclic(3)), ("Z4", cyclic(4)),
            ("Z6", cyclic(6)), ("Z8", cyclic(8)),
            ("V4", klein), ("D6", dihedral6), ("D8", dihedral8), ("Q8", quaternion),
        ]

        @testset "identity map first" begin
            for (name, group) in named_groups
                @test group_isomorphism(group, group) == 1:group_order(group)
            end
        end

        @testset "non-isomorphic" begin
            for (name1, group1) in named_groups, (name2, group2) in named_groups
                name1 == name2 && continue
                @test isnothing(group_isomorphism(group1, group2))
            end
            @test isnothing(group_isomorphism(quaternion, dihedral8))
            @test isnothing(group_isomorphism(dihedral8, quaternion))
        end

        @testset "relabelled copies" begin
            for (name, group) in named_groups
                n = group_order(group)
                # a few fixed relabellings: reversal, rotation, and an interleaving
                relabellings = [
                    vcat([1], n:-1:2),
                    vcat([1], circshift(2:n, 1)),
                    vcat([1], [i for i in 2:n if iseven(i)], [i for i in 2:n if isodd(i)]),
                ]
                for p in relabellings
                    group2 = relabel(group, p)
                    ϕ = group_isomorphism(group, group2)
                    @test !isnothing(ϕ)
                    @test isisomorphism(ϕ, group, group2)
                    ψ = group_isomorphism(group2, group)
                    @test !isnothing(ψ)
                    @test isisomorphism(ψ, group2, group)
                end
            end
            let p = [1, 6, 3, 8, 2, 5, 7, 4]
                group2 = relabel(dihedral8, p)
                @test group2 != dihedral8
                ϕ = group_isomorphism(dihedral8, group2)
                @test !isnothing(ϕ)
                @test isisomorphism(ϕ, dihedral8, group2)
            end
        end

        @testset "all subgroups of the holohedral point groups" begin
            # Every crystallographic point group is a subgroup of m-3m (order 48)
            # or of 6/mmm (order 24).
            cubic = make_group([[0 -1 0; 1 0 0; 0 0 1], [0 0 1; 1 0 0; 0 1 0], [-1 0 0; 0 -1 0; 0 0 -1]])
            hexagonal = make_group([[1 -1 0; 1 0 0; 0 0 1], [0 1 0; 1 0 0; 0 0 1], [-1 0 0; 0 -1 0; 0 0 -1]])
            @test group_order(cubic) == 48
            @test group_order(hexagonal) == 24

            function all_subgroups(group::FiniteGroup)
                n = group_order(group)
                subgroups = Set{Vector{Int}}([[1]])
                frontier = [[1]]
                while !isempty(frontier)
                    next_frontier = Vector{Int}[]
                    for h in frontier, g in 1:n
                        g in h && continue
                        h2 = sort(collect(generate_subgroup(group, vcat(h, g))))
                        if !(h2 in subgroups)
                            push!(subgroups, h2)
                            push!(next_frontier, h2)
                        end
                    end
                    frontier = next_frontier
                end
                return sort(collect(subgroups))
            end

            # the subgroup with elements `h` (sorted, h[1] == 1) as a group of its own
            function subgroup_as_group(group::FiniteGroup, h::Vector{Int})
                mtab = group_multiplication_table(group)
                index = Dict(x => i for (i, x) in enumerate(h))
                return FiniteGroup([index[mtab[x, y]] for x in h, y in h])
            end

            for (group, subgroup_count) in [(cubic, 98), (hexagonal, 54)]
                n = group_order(group)
                mtab = group_multiplication_table(group)
                inverse = [findfirst(isequal(1), mtab[x, :]) for x in 1:n]
                hs = all_subgroups(group)
                @test length(hs) == subgroup_count
                gs = [subgroup_as_group(group, h) for h in hs]

                for (h, g1) in zip(hs, gs)
                    m = group_order(g1)
                    @test group_isomorphism(g1, g1) == 1:m
                    # relabelled copy
                    let g2 = relabel(g1, vcat([1], m:-1:2))
                        ϕ = group_isomorphism(g1, g2)
                        @test !isnothing(ϕ) && isisomorphism(ϕ, g1, g2)
                    end
                    # conjugate subgroups are isomorphic
                    for x in 1:n
                        h2 = sort([mtab[mtab[x, y], inverse[x]] for y in h])
                        h2 == h && continue
                        g2 = subgroup_as_group(group, h2)
                        ϕ = group_isomorphism(g1, g2)
                        @test !isnothing(ϕ) && isisomorphism(ϕ, g1, g2)
                    end
                end

                # whatever is returned is an isomorphism, and existence is symmetric
                for (i, g1) in enumerate(gs), (j, g2) in enumerate(gs)
                    (i < j && group_order(g1) == group_order(g2)) || continue
                    ϕ = group_isomorphism(g1, g2)
                    ψ = group_isomorphism(g2, g1)
                    @test isnothing(ϕ) == isnothing(ψ)
                    @test isnothing(ϕ) || isisomorphism(ϕ, g1, g2)
                    @test isnothing(ψ) || isisomorphism(ψ, g2, g1)
                end
            end
        end

        @testset "same periods and class sizes" begin
            # Z4 ⋊ Z4 and Q8 × Z2 have the same element orders and the same
            # conjugacy class sizes, but they are not isomorphic.
            group1 = make_group(
                [(1, 0), (0, 1)];
                product=(x, y) -> (mod(x[1] + (iseven(x[2]) ? y[1] : -y[1]), 4), mod(x[2] + y[2], 4))
            )
            group2 = make_group(
                [([im 0; 0 -im], 0), ([0 1; -1 0], 0), ([1 0; 0 1], 1)];
                product=(x, y) -> (x[1] * y[1], mod(x[2] + y[2], 2))
            )
            @test group_order(group1) == 16
            @test group_order(group2) == 16
            @test sort(group1.period_lengths) == sort(group2.period_lengths)
            @test sort(length.(group1.conjugacy_classes)) == sort(length.(group2.conjugacy_classes))
            @test isnothing(group_isomorphism(group1, group2))
            @test isnothing(group_isomorphism(group2, group1))
            let p = vcat([1], 16:-1:2)
                group1p = relabel(group1, p)
                ϕ = group_isomorphism(group1, group1p)
                @test !isnothing(ϕ)
                @test isisomorphism(ϕ, group1, group1p)
            end
        end
    end

    @testset "directproduct" begin
        z2 = FiniteGroup([1 2; 2 1])
        z3 = FiniteGroup([1 2 3; 2 3 1; 3 1 2])
        @test directproduct(z2) == z2
        group = directproduct(z2, z3)
        @test group_order(group) == 6
        @test isabelian(group)
        # elements are ordered with the index of the first group changing fastest
        for i1 in 1:2, i2 in 1:3, j1 in 1:2, j2 in 1:3
            i = i1 + 2 * (i2 - 1)
            j = j1 + 2 * (j2 - 1)
            k = group_product(z2, i1, j1) + 2 * (group_product(z3, i2, j2) - 1)
            @test group_product(group, i, j) == k
        end
        @test group_order(directproduct(z2, z3, z2)) == 12
        @test_throws MethodError directproduct()
    end
end
