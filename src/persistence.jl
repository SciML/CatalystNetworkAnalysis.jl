### TODO
#   endotactic networks
#   permanence in networks
#   improve efficiency of siphon detection

"""
    ispersistent(rs::ReactionSystem)

Determine whether a reaction system is persistent.

A persistent system does not allow a species that starts with positive
concentration to asymptotically approach zero. The current structural test is
conclusive for some conservative systems and returns `:INCONCLUSIVE` for the
remaining cases.

# Arguments

- `rs`: reaction system to analyze.

# Returns

One of `:PERSISTENT`, `:NOT_PERSISTENT`, or `:INCONCLUSIVE`.
"""
function ispersistent(rs::ReactionSystem)
    siphons = minimalsiphons(rs)
    conservative = isconservative(rs)
    consistent = isconsistent(rs)
    S = netstoichmat(rs)

    # Conservative case
    if conservative
        all(s -> !iscritical(s, S), siphons) && return :PERSISTENT
        !consistent && return :NOT_PERSISTENT
    end

    return :INCONCLUSIVE
end

###############
### SIPHONS ###
###############

"""
    minimalsiphons(rs::ReactionSystem)

Construct the minimal siphons of a reaction system.

A siphon is a set of species that can be switched off: if every species in
the set has zero concentration, the species in the set remain zero. A minimal
siphon contains no siphon as a strict subset.

# Arguments

- `rs`: reaction system to analyze.

# Keyword Arguments

- `algorithm`: either `:SMT` (the default) for the satisfiability-based
  method or `:ALG` for the algebraic method.

# Returns

A vector of vectors of one-based species indices, one vector for each minimal
siphon.

# Throws

An error if `algorithm` is neither `:SMT` nor `:ALG`.
"""
function minimalsiphons(rs::ReactionSystem; algorithm = :SMT)
    if algorithm == :SMT
        return minimalsiphons_smt(rs)
    elseif algorithm == :ALG
        return minimalsiphons_alg(rs)
    else
        error("Invalid algorithm specified")
    end
end

function minimalsiphons_smt(rs::ReactionSystem)
    ns = numspecies(rs)
    ns == 0 && return Vector{Int}[]
    sm = speciesmap(rs)

    producers = [Vector{Vector{Int}}() for _ in 1:ns]
    forbidden = falses(ns)

    for rx in reactions(rs)
        sub_idx = Int[sm[sub] for sub in rx.substrates]
        prod_idx = Int[sm[prod] for prod in rx.products]
        for p in prod_idx
            if isempty(sub_idx)
                forbidden[p] = true
            elseif p ∉ sub_idx
                push!(producers[p], sub_idx)
            end
        end
    end

    for p in 1:ns
        unique!(producers[p])
    end

    avail = .!forbidden
    must = falses(ns)
    results = Vector{Int}[]
    _find_minimal_siphons!(results, must, avail, producers, falses(ns))
    return results
end

function _maximal_siphon!(avail::BitVector, producers::Vector{Vector{Vector{Int}}})
    ns = length(avail)
    changed = true
    while changed
        changed = false
        for p in 1:ns
            avail[p] || continue
            for subs in producers[p]
                if !any(s -> avail[s], subs)
                    avail[p] = false
                    changed = true
                    break
                end
            end
        end
    end
    return avail
end

function _is_siphon(set::BitVector, producers::Vector{Vector{Vector{Int}}})
    for p in 1:length(set)
        set[p] || continue
        for subs in producers[p]
            any(s -> set[s], subs) || return false
        end
    end
    return true
end

function _is_minimal_siphon(
        set::BitVector, producers::Vector{Vector{Vector{Int}}}, scratch::BitVector
    )
    for x in 1:length(set)
        set[x] || continue
        copyto!(scratch, set)
        scratch[x] = false
        _maximal_siphon!(scratch, producers)
        any(scratch) && return false
    end
    return true
end

function _find_minimal_siphons!(
        results::Vector{Vector{Int}}, must::BitVector, avail::BitVector,
        producers::Vector{Vector{Vector{Int}}}, scratch::BitVector
    )
    _maximal_siphon!(avail, producers)
    any(avail) || return nothing

    ns = length(must)
    for i in 1:ns
        (must[i] && !avail[i]) && return nothing
    end

    changed = true
    while changed
        changed = false
        for p in 1:ns
            must[p] || continue
            for subs in producers[p]
                covered = false
                cnt = 0
                last_s = 0
                for s in subs
                    if must[s]
                        covered = true
                        break
                    elseif avail[s]
                        cnt += 1
                        last_s = s
                    end
                end
                if !covered && cnt == 1
                    must[last_s] = true
                    changed = true
                end
            end
        end
    end

    if any(must) && _is_siphon(must, producers)
        if _is_minimal_siphon(must, producers, scratch)
            push!(results, findall(must))
        end
        return nothing
    end

    branch_s = 0
    if any(must)
        for p in 1:ns
            must[p] || continue
            for subs in producers[p]
                any(u -> must[u], subs) && continue
                for s in subs
                    if avail[s]
                        branch_s = s
                        break
                    end
                end
                branch_s != 0 && break
            end
            branch_s != 0 && break
        end
    else
        branch_s = findfirst(avail)
    end

    avail_exc = copy(avail)
    avail_exc[branch_s] = false
    _find_minimal_siphons!(results, copy(must), avail_exc, producers, scratch)

    must_inc = copy(must)
    must_inc[branch_s] = true
    _find_minimal_siphons!(results, must_inc, avail, producers, scratch)
    return nothing
end

function removesupersets(indexsets)
    indexsets = sort(indexsets, by = length)
    minimalsets = Array{Int64}[]

    for s in indexsets
        if !any(ms -> issubset(ms, s), minimalsets)
            push!(minimalsets, s)
        end
    end
    return minimalsets
end

# TODO: Check if this can handle open reaction networks
function minimalsiphons_alg(rs::ReactionSystem)
    sm = speciesmap(rs)
    specs = species(rs)
    complexes, D = reactioncomplexes(rs)
    rxns = reactions(rs)

    R, vars = polynomial_ring(QQ, string.(species(rs)))

    cm = []
    for c in complexes
        if isempty(c)
            push!(cm, 0)
        else
            monomial = prod([vars[rce.speciesid]^rce.speciesstoich for rce in c])
            push!(cm, monomial)
        end
    end

    ideal_generators = []
    for r in 1:length(rxns)
        s = findfirst(==(-1), @view D[:, r])
        p = findfirst(==(1), @view D[:, r])
        polynomial = cm[s] * (cm[p] - cm[s])
        push!(ideal_generators, polynomial)
    end
    I = ideal(R, ideal_generators)

    return siphons = [indexin(gens(prime), vars) for prime in minimal_primes(I)]
end

"""
    iscritical(siphon, S)

Check whether a siphon is critical.

A siphon is critical when it does not contain the support of a positive
conservation law. A reaction network with a critical siphon cannot be
persistent.

# Arguments

- `siphon`: one-based species indices defining the siphon.
- `S`: stoichiometric matrix for the reaction system.

# Returns

`true` when `siphon` is critical and `false` otherwise.
"""
function iscritical(siphon::Vector, S::Matrix)
    # Takes the rows of the stoichiometric matrix corresponding to the siphon species
    S_r = S[siphon, :]

    # If there is a non-negative vector in the nullspace of S_red', then there is a positive conservation law with a support that is the subset of the siphon, and the siphon is not critical
    conslaws_r = conservationlaws(S_r)
    return !has_positive_solution(copy(conslaws_r'), nonneg = true)
end
