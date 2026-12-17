# Selecting variants by chromosomes, positions and the IDs of the annotation

# A chromosome as it is in the file, e.g. 22 is "22"
_chrom_name(x::AbstractString) = String(x)
_chrom_name(x::Integer) = string(x)
_chrom_name(x) = throw(ArgumentError("$(repr(x)) is not a chromosome"))

_vector(x::AbstractVector) = x
_vector(x) = [x]

# Whether a limit is not given
_no_limit(x) = x === nothing || x === missing || isnan(x)

# The selected variants in a run
_within(variant::Indices, run::UnitRange{Int}) =
    variant[searchsortedfirst(variant, first(run)):searchsortedlast(variant, last(run))]

# Join parts that follow each other; a range does not become a vector if possible
function _join(parts::Vector{Indices})
    out = Indices[]
    for x in parts
        isempty(x) && continue
        if !isempty(out) && x isa UnitRange && out[end] isa UnitRange && last(out[end]) + 1 == first(x)
            out[end] = first(out[end]):last(x)
        else
            push!(out, x)
        end
    end
    length(out) == 1 && return out[1]
    return _compact(reduce(vcat, out; init=Int[]))
end

# Keep the samples and select these variants
function _set_variant(f::SeqVarGDSFile, variant::Indices, verbose::Bool)
    f.filters[end] = Selection(selection(f).sample, variant)
    verbose && _report("variants", variant)
    return nothing
end

"""
    seqSetFilterChrom(file, include=nothing; is_num=missing, from_bp=nothing, to_bp=nothing,
                      intersect=false, verbose=true)

Select the variants on chromosomes, or in regions of chromosomes. The selection of samples
is kept.

# Arguments
- `include`: the chromosomes, e.g. `22`, `"X"` or `["1", "X"]`; all of them if `nothing`
- `is_num`: if `true`, only chromosomes whose name is a number; if `false`, only the others
- `from_bp`, `to_bp`: the first and the last position of the region on each of the
  chromosomes in `include`; `missing` or `nothing` for no limit. A chromosome with
  several regions is given several times.
- `intersect`: if `true`, select out of the current selection
- `verbose`: if `true`, print the number of selected variants

# Examples
```jldoctest
julia> f = seqOpen(seqExampleFileName("KG_Phase1"));

julia> seqSetFilterChrom(f, 22; from_bp=16_000_000, to_bp=17_000_000)
# of selected variants: 103

julia> seqSetFilterChrom(f, [22, 22]; from_bp=[missing, 51_000_000], to_bp=[17_000_000, missing])
# of selected variants: 227

julia> seqClose(f)
```
"""
function seqSetFilterChrom(f::SeqVarGDSFile, include=nothing; is_num::Union{Bool,Missing}=missing,
                           from_bp=nothing, to_bp=nothing, intersect::Bool=false, verbose::Bool=true)
    region = from_bp !== nothing || to_bp !== nothing
    include === nothing && region &&
        throw(ArgumentError("`from_bp` and `to_bp` need the chromosomes in `include`"))
    x = chrom_index(f)
    chrom = include === nothing ? unique(x.value) : _chrom_name.(_vector(include))
    from = region ? _limits_bp(from_bp, length(chrom), Int32(0), "from_bp") : Int32[]
    to = region ? _limits_bp(to_bp, length(chrom), typemax(Int32), "to_bp") : Int32[]

    # the regions on each chromosome
    wanted = Dict{String,Vector{Int}}()
    for (k, c) in enumerate(chrom)
        is_num === missing || is_num == occursin(r"^[+-]?\d+$", c) || continue
        push!(get!(() -> Int[], wanted, c), k)
    end
    ranges = region ? Dict(c => _merge_ranges(from[k], to[k]) for (c, k) in wanted) : nothing

    current = intersect ? selection(f).variant : (1:f.nvariant)
    parts = Indices[]
    for (k, c) in enumerate(x.value)
        haskey(wanted, c) || continue
        part = _within(current, _run(x, k))
        if region
            found = Int[]
            each_position((i, _) -> push!(found, i), position_index(f), part, ranges[c]...)
            part = _compact(found)
        end
        push!(parts, part)
    end
    return _set_variant(f, _join(parts), verbose)
end

function _limits_bp(x, n::Int, none::Int32, name)
    x === nothing && return fill(none, n)
    v = _vector(x)
    length(v) == n || throw(DimensionMismatch("`$name` should have the same length as `include`"))
    return Int32[_no_limit(i) ? none : clamp(i, 0, typemax(Int32)) for i in v]
end

# Ranges in ascending order that do not overlap
function _merge_ranges(from::Vector{Int32}, to::Vector{Int32})
    a, b = Int32[], Int32[]
    for k in sortperm(from)
        from[k] <= to[k] || continue
        if !isempty(b) && from[k] <= b[end]
            b[end] = max(b[end], to[k])
        else
            push!(a, from[k])
            push!(b, to[k])
        end
    end
    return a, b
end

"""
    seqSetFilterPos(file, chr, pos, ref=nothing, alt=nothing; intersect=false, multi_pos=true,
                    ret_idx=false, verbose=true)

Select the variants at positions of chromosomes, and with given alleles. The selection of
samples is kept.

# Arguments
- `chr`: a chromosome for all positions, or one for each of them
- `pos`: the positions
- `ref`, `alt`: the reference and the alternative allele at each position, as in the
  variables "#ref" and "#alt" of [`seqGetData`](@ref); `missing` matches all alleles
- `intersect`: if `true`, select out of the current selection
- `multi_pos`: if `true`, all variants that match are selected, otherwise only the first
  one for each position
- `ret_idx`: if `true`, return the index in the selection of the first variant that
  matches, for each position; `nothing` if there is none
- `verbose`: if `true`, print the number of selected variants

# Examples
```jldoctest
julia> f = seqOpen(seqExampleFileName("KG_Phase1"));

julia> seqSetFilterPos(f, 22, [16059752, 16051497, 12345]; ret_idx=true)
# of selected variants: 2
3-element Vector{Union{Nothing, Int64}}:
 2
 1
  nothing

julia> seqSetFilterPos(f, 22, [16051497, 16059752], ["A", "G"], ["G", "T"])
# of selected variants: 1

julia> seqGetData(f, "#chrom_pos_allele")
1-element Vector{String}:
 "22:16051497_A_G"

julia> seqClose(f)
```
"""
function seqSetFilterPos(f::SeqVarGDSFile, chr, pos, ref=nothing, alt=nothing; intersect::Bool=false,
                         multi_pos::Bool=true, ret_idx::Bool=false, verbose::Bool=true)
    chr, pos = _vector(chr), _vector(pos)
    n = length(pos)
    length(chr) == 1 || length(chr) == n ||
        throw(DimensionMismatch("`chr` should be one chromosome or have the same length as `pos`"))
    (ref === nothing) == (alt === nothing) ||
        throw(ArgumentError("`ref` and `alt` should be given both"))
    if ref !== nothing
        ref, alt = _vector(ref), _vector(alt)
        length(ref) == length(alt) == n ||
            throw(DimensionMismatch("`ref` and `alt` should have the same length as `pos`"))
    end

    # the positions on each chromosome
    query = Dict{String,Vector{Int}}()
    for k in 1:n
        c = chr[length(chr) == 1 ? 1 : k]
        c === missing || pos[k] === missing || push!(get!(() -> Int[], query, _chrom_name(c)), k)
    end

    x = chrom_index(f)
    current = intersect ? selection(f).variant : (1:f.nvariant)
    match = zeros(Int, n)                                   # the first one, 0 for none
    found = Int[]
    for (c, ks) in query
        at = sort!(unique!(Int32[pos[k] for k in ks]))
        variant, position = Int[], Int32[]
        for r in findall(==(c), x.value)
            each_position(position_index(f), _within(current, _run(x, r)), at, at) do i, p
                push!(variant, i)
                push!(position, p)
            end
        end
        isempty(variant) && continue
        allele = ref === nothing ? String[] : _get_vector(f, "allele", _compact(variant))
        order = sortperm(position)                          # equal positions: order of the file
        position = position[order]
        for k in ks, j in view(order, searchsorted(position, pos[k]))
            ref === nothing || _same_alleles(allele[j], ref[k], alt[k]) || continue
            match[k] == 0 && (match[k] = variant[j])
            (multi_pos || match[k] == variant[j]) && push!(found, variant[j])
        end
    end
    found = unique!(sort!(found))
    _set_variant(f, _compact(found), verbose)
    ret_idx || return nothing
    return Union{Nothing,Int}[i == 0 ? nothing : searchsortedfirst(found, i) for i in match]
end

# Whether the alleles of a variant, e.g. "A,C,G", are `ref` and `alt`
function _same_alleles(allele::String, ref, alt)
    i = something(findfirst(',', allele), ncodeunits(allele) + 1)
    ref === missing || SubString(allele, 1, prevind(allele, i)) == ref || return false
    return alt === missing || (i <= ncodeunits(allele) && SubString(allele, i + 1) == alt)
end

"""
    seqSetFilterAnnotID(file, id; ret_idx=false, verbose=true)

Select the variants by their IDs in "annotation/id", e.g. RS IDs. The selection of samples
is kept. `missing`, `""` and `"."` do not match any variant.

If `ret_idx` is `true`, return the index in the selection of the first variant with each of
the IDs; `nothing` if there is none.

# Examples
```jldoctest
julia> f = seqOpen(seqExampleFileName("KG_Phase1"));

julia> seqSetFilterAnnotID(f, ["rs139717388", "rs141578542"])
# of selected variants: 2

julia> seqGetData(f, "annotation/id")
2-element Vector{String}:
 "rs141578542"
 "rs139717388"

julia> seqClose(f)
```
"""
function seqSetFilterAnnotID(f::SeqVarGDSFile, id; ret_idx::Bool=false, verbose::Bool=true)
    id = _vector(id)
    all(s -> s === missing || s isa AbstractString, id) ||
        throw(ArgumentError("`id` should have strings"))
    wanted = Set{String}(s for s in id if !(s === missing || s in ("", ".")))
    node = _node(f, "annotation/id", f.nvariant)
    found = Int[]
    first_of = Dict{String,Int}()                           # the index in `found`
    for start in 1:65536:f.nvariant
        part = read_gdsn(node, [start], [min(65536, f.nvariant - start + 1)])
        for (k, s) in enumerate(part)
            s in wanted || continue
            push!(found, start + k - 1)
            get!(first_of, s, length(found))
        end
    end
    _set_variant(f, _compact(found), verbose)
    return ret_idx ? Union{Nothing,Int}[s === missing ? nothing : get(first_of, s, nothing) for s in id] :
        nothing
end
