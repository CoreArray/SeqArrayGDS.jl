# The filter of samples and variants

"""The current selection of a file."""
selection(f::SeqVarGDSFile) = last(f.filters)

# Indices in ascending order without duplicates, as a range if they are one
function _compact(i::Vector{Int})
    isempty(i) && return 1:0
    return i[end] - i[1] + 1 == length(i) ? (i[1]:i[end]) : i
end

# A part of the selected variants
_subset(sel::Selection, part::UnitRange{Int}) =
    Selection(sel.sample, (v = sel.variant[part]; v isa UnitRange ? v : _compact(v)))

# The indices selected by `sel`, out of `n` samples or variants
_indices(sel::AbstractVector{Bool}, n::Int, name) = length(sel) == n ? _compact(findall(sel)) :
    throw(DimensionMismatch("The length of `$name` ($(length(sel))) should be $n"))
_indices(sel::Integer, n::Int, name) = _indices([sel], n, name)
function _indices(sel::AbstractVector{<:Integer}, n::Int, name)
    all(i -> 1 <= i <= n, sel) ||
        throw(ArgumentError("The indices in `$name` should be between 1 and $n"))
    return _compact(issorted(sel; lt = <=) ? collect(Int, sel) : sort!(unique(Int.(sel))))
end
_indices(sel::AbstractVector, n::Int, name) = isempty(sel) ? (1:0) :
    throw(ArgumentError("`$name` should have indices or Bool values"))

_count_text(n::Int) = replace(string(n), r"(?<=\d)(?=(\d{3})+$)" => ",")
_report(what, i::Indices) = println("# of selected $what: ", _count_text(length(i)))

"""
    seqSetFilter(file; sample_id, variant_id, sample_sel, variant_sel, action="set",
                 ret_idx=false, warn=true, verbose=true)

Select samples and variants. Other functions such as [`seqGetData`](@ref) use the
selected ones only.

# Arguments
- `sample_id`, `variant_id`: the IDs of the selected samples or variants, see "sample.id"
  and "variant.id"; IDs that are not in the file are ignored
- `sample_sel`, `variant_sel`: indices, or a `Bool` for each sample or variant
- `action`: `"set"` sets the filter; `"intersect"` selects out of the current selection,
  and then `sample_sel` and `variant_sel` refer to the selected samples and variants;
  `"push"` saves the filter on a stack, `"push+set"` and `"push+intersect"` save it and
  set a new one, and `"pop"` restores the filter saved last
- `ret_idx`: if `true`, return the position of each ID or index of the input in the
  selection, as `(sample_idx, variant_idx)`; `nothing` for an ID that is not found
- `warn`: if `true`, warn if indices are not in ascending order, since data are always
  read in the order of the file
- `verbose`: if `true`, print the number of selected samples and variants

Without any of the IDs and indices, all samples and variants are selected. If only
samples are given, the selection of variants is kept, and the other way round.

# Examples
```jldoctest
julia> f = seqOpen(seqExampleFileName("KG_Phase1"));

julia> seqSetFilter(f; sample_id=["HG00097", "HG00096"], variant_sel=11:13)
# of selected samples: 2
# of selected variants: 3

julia> seqGetData(f, "sample.id")
2-element Vector{String}:
 "HG00096"
 "HG00097"

julia> seqClose(f)
```
"""
function seqSetFilter(f::SeqVarGDSFile; sample_id=nothing, variant_id=nothing,
                      sample_sel=nothing, variant_sel=nothing, action::AbstractString="set",
                      ret_idx::Bool=false, warn::Bool=true, verbose::Bool=true)
    action in ("set", "intersect", "push", "push+set", "push+intersect", "pop") ||
        throw(ArgumentError("Invalid `action`: \"$action\""))
    none = all(isnothing, (sample_id, variant_id, sample_sel, variant_sel))
    if action in ("push", "pop")
        none || throw(ArgumentError("No sample or variant can be given with the action \"$action\""))
        action == "push" ? seqFilterPush(f) : seqFilterPop(f)
        return nothing
    end
    for (id, sel, name) in ((sample_id, sample_sel, "sample"), (variant_id, variant_sel, "variant"))
        id === nothing || sel === nothing ||
            throw(ArgumentError("`$(name)_id` and `$(name)_sel` cannot be given both"))
    end

    cur = selection(f)
    intersect = endswith(action, "intersect")
    all_of(n, i) = intersect ? i : (1:n)
    sample, sample_idx = none ? (all_of(f.nsample, cur.sample), nothing) :
        _select(f, "sample", all_of(f.nsample, cur.sample), cur.sample, sample_id, sample_sel, ret_idx, warn)
    variant, variant_idx = none ? (all_of(f.nvariant, cur.variant), nothing) :
        _select(f, "variant", all_of(f.nvariant, cur.variant), cur.variant, variant_id, variant_sel, ret_idx, warn)

    # nothing is changed before all arguments are known to be valid
    startswith(action, "push") && seqFilterPush(f)
    f.filters[end] = Selection(sample, variant)
    if verbose
        (none || sample_id !== nothing || sample_sel !== nothing) && _report("samples", sample)
        (none || variant_id !== nothing || variant_sel !== nothing) && _report("variants", variant)
    end
    return ret_idx ? (; sample_idx, variant_idx) : nothing
end

# Select out of `from` by IDs or by indices, `old` is the selection if neither is given.
# Return the selection and, if `ret_idx`, the positions of the input in it.
function _select(f, name, from::Indices, old::Indices, id, sel, ret_idx::Bool, warn::Bool)
    if id !== nothing
        id isa AbstractVector || (id = [id])
        ids = _read(index_gdsn(f, name * ".id"), from)
        wanted = Set(id)
        found = _compact(findall(in(wanted), ids))
        return _compact(collect(Int, from[found])), ret_idx ? indexin(id, ids[found]) : nothing
    elseif sel !== nothing
        i = _indices(sel, length(from), name * "_sel")
        if sel isa AbstractVector{Bool}
            idx = ret_idx ? collect(eachindex(i)) : nothing
        else
            warn && sel isa AbstractVector && !issorted(sel; lt = <=) &&
                @warn "The indices in `$(name)_sel` are not in ascending order or have duplicates; data are read in the order of the file"
            idx = ret_idx ? indexin(sel isa AbstractVector ? sel : [sel], i) : nothing
        end
        return _compact(collect(Int, from[i])), idx
    end
    return old, nothing
end

"""
    seqResetFilter(file; sample=true, variant=true, verbose=true)

Select all samples and all variants, or just one of the two.
"""
function seqResetFilter(f::SeqVarGDSFile; sample::Bool=true, variant::Bool=true, verbose::Bool=true)
    cur = selection(f)
    new = Selection(sample ? (1:f.nsample) : cur.sample, variant ? (1:f.nvariant) : cur.variant)
    f.filters[end] = new
    if verbose
        sample && _report("samples", new.sample)
        variant && _report("variants", new.variant)
    end
    return nothing
end

"""
    seqGetFilter(file) -> (sample_sel, variant_sel)

The current filter: whether each sample and each variant of the file is selected, as
two `BitVector`s.
"""
function seqGetFilter(f::SeqVarGDSFile)
    flags(i, n) = (b = falses(n); b[i] .= true; b)
    sel = selection(f)
    return (sample_sel = flags(sel.sample, f.nsample), variant_sel = flags(sel.variant, f.nvariant))
end

"""
    seqFilterPush(file)

Save the current filter on a stack, for [`seqFilterPop`](@ref).
"""
seqFilterPush(f::SeqVarGDSFile) = (push!(f.filters, selection(f)); nothing)

"""
    seqFilterPop(file)

Restore the filter saved last by [`seqFilterPush`](@ref).
"""
function seqFilterPop(f::SeqVarGDSFile)
    length(f.filters) > 1 || throw(ArgumentError("No filter has been saved"))
    pop!(f.filters)
    return nothing
end
