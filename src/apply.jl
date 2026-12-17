# Applying a function to the selected variants

function _check_apply(as_is, var_index, bsize)
    as_is in ("none", "list", "unlist") ||
        throw(ArgumentError("`as_is` should be \"none\", \"list\" or \"unlist\""))
    var_index in ("none", "relative", "absolute") ||
        throw(ArgumentError("`var_index` should be \"none\", \"relative\" or \"absolute\""))
    bsize >= 1 || throw(ArgumentError("`bsize` should be at least 1"))
    return nothing
end

_names(name::AbstractString) = [String(name)]
function _names(names::AbstractVector{<:AbstractString})
    isempty(names) && throw(ArgumentError("No variable is given"))
    return String.(names)
end

# The results in the form given by `as_is`
function _finish(res::Vector{Any}, as_is)
    as_is == "none" && return nothing
    as_is == "list" && return res
    any(x -> x isa AbstractArray, res) || return identity.(res)     # one value each
    return reduce(vcat, identity.(res))
end

"""
    seqBlockApply(fun, file, name; as_is="none", var_index="none", bsize=1024,
                  padNA=true, tolist=false)

Apply a function to the selected variants in blocks, so that only the data of a block are
in memory.

`fun(x)` is called with the data of each block, as [`seqGetData`](@ref) returns them for
`name`. If `name` is a vector of names, the data of each variable are an argument of its
own: `fun(x1, x2, ...)`. The filter of `file` is set to the variants of the block while
`fun` is called.

# Arguments
- `as_is`: `"none"` returns `nothing`, `"list"` a vector with the result of each block,
  and `"unlist"` concatenates the results
- `var_index`: the first argument of `fun` is the index of the first variant of the block
  in the selection if `"relative"`, or in the file if `"absolute"`
- `bsize`: the number of variants in a block
- `padNA`, `tolist`: see `seqGetData`

# Examples
The frequency of the reference allele, without missing genotypes:
```jldoctest
julia> f = seqOpen(seqExampleFileName("KG_Phase1"));

julia> af = seqBlockApply(f, "#dosage"; as_is="unlist") do x
           [sum(Int, col) / 2length(col) for col in eachcol(x)]
       end;

julia> length(af), round(sum(af) / length(af); digits=4)
(19773, 0.9286)

julia> seqClose(f)
```
"""
function seqBlockApply(fun::Function, f::SeqVarGDSFile, name; as_is::AbstractString="none",
                       var_index::AbstractString="none", bsize::Integer=1024,
                       padNA::Bool=true, tolist::Bool=false)
    _check_apply(as_is, var_index, bsize)
    names = _names(name)
    res = Any[]
    _each_block(f, bsize) do sel, start
        x = [_get_data(f, sel, nm, padNA, tolist) for nm in names]
        index = var_index == "none" ? () : (var_index == "relative" ? start : first(sel.variant),)
        r = fun(index..., x...)
        as_is == "none" || push!(res, r)
    end
    return _finish(res, as_is)
end

# Call `fun(selection, start)` for blocks of the selected variants, with the filter set to
# the block; `start` is the position of its first variant in the selection.
function _each_block(fun, f::SeqVarGDSFile, bsize::Integer)
    saved = copy(f.filters)
    sel = selection(f)
    try
        for start in 1:Int(bsize):length(sel.variant)
            part = sel.variant[start:min(start + Int(bsize) - 1, length(sel.variant))]
            block = Selection(sel.sample, part isa UnitRange ? part : _compact(part))
            f.filters = [saved; block]
            fun(block, start)
        end
    finally
        f.filters = saved
    end
    return nothing
end

"""
    seqApply(fun, file, name; as_is="none", var_index="none", padNA=true)

Apply a function to each selected variant.

`fun(x)` is called with the data of a variant: the part of what [`seqGetData`](@ref)
returns for `name` that belongs to the variant, e.g. a matrix (ploidy × sample) for
"genotype", a vector for "#dosage", or a number for "position". For data of variable
length, it is the array with the values of the variant. If `name` is a vector of names,
the data of each variable are an argument of its own: `fun(x1, x2, ...)`.

`as_is` and `var_index` are the same as those of [`seqBlockApply`](@ref), which is faster
if `fun` can deal with many variants at once.

# Examples
```jldoctest
julia> f = seqOpen(seqExampleFileName("KG_Phase1"));

julia> seqSetFilter(f; variant_sel=1:4, verbose=false)

julia> seqApply(f, ["position", "#dosage_alt"]; as_is="unlist") do pos, x
           pos => count(>(0), x)
       end
4-element Vector{Pair{Int32, Int64}}:
 16051497 => 589
 16059752 => 124
 16060301 => 1
 16060451 => 1

julia> seqClose(f)
```
"""
function seqApply(fun::Function, f::SeqVarGDSFile, name; as_is::AbstractString="none",
                  var_index::AbstractString="none", padNA::Bool=true)
    _check_apply(as_is, var_index, 1)
    names = _names(name)
    for nm in names
        (startswith(nm, "sample.") || nm in ("#sample_index", "\$sample_index", "#chromosome", "\$chromosome")) &&
            throw(ArgumentError("'$nm' has no data for each variant"))
    end
    sel = selection(f)
    res = Any[]
    for start in 1:1024:length(sel.variant)
        part = sel.variant[start:min(start + 1023, length(sel.variant))]
        block = Selection(sel.sample, part isa UnitRange ? part : _compact(part))
        x = [_by_variant(_get_data(f, block, nm, padNA, true)) for nm in names]
        for (k, i) in enumerate(part)
            index = var_index == "none" ? () : (var_index == "relative" ? start + k - 1 : i,)
            r = fun(index..., (y(k) for y in x)...)
            as_is == "none" || push!(res, r)
        end
    end
    return _finish(res, as_is)
end

# A function that gives the data of the k-th variant
_by_variant(x::AbstractVector) = k -> x[k]
_by_variant(x::AbstractMatrix) = k -> x[:, k]
_by_variant(x::AbstractArray{<:Any,3}) = k -> x[:, :, k]
