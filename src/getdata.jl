# Reading the data of the selected samples and variants

"""
    SeqVarDataList

Data with a variable number of values per variant: `length` has the number of values of
each variant, and `data` has the values of the variants one after another, in its last
dimension.
"""
struct SeqVarDataList{A<:Array}
    length::Vector{Int32}
    data::A
end

Base.:(==)(a::SeqVarDataList, b::SeqVarDataList) = a.length == b.length && isequal(a.data, b.data)
Base.show(io::IO, x::SeqVarDataList) = print(io, "SeqVarDataList of ", length(x.length),
    " variants: ", summary(x.data))

"""
    seqGetData(file, name; padNA=true, tolist=false)
    seqGetData(file, names; ...) -> Dict

Read a variable for the selected samples and variants, see [`seqSetFilter`](@ref). With a
vector of names, the variables are returned in a `Dict`.

# Variables
- "sample.id", "variant.id", "position", "chromosome", "allele", "annotation/id",
  "annotation/qual", "annotation/filter", and "sample.annotation/NAME"
- "genotype": alleles in an array (ploidy × sample × variant) of `UInt8`, 0 for the
  reference allele, 1 for the first alternative allele, and so on. `0xFF` is missing.
  If the alleles of a selected variant need more than one byte, it is an array of a
  wider type, whose `typemax` is missing.
- "phase": 1 for phased genotypes, a matrix (sample × variant) for diploid data
- "annotation/info/NAME": a vector with one value per variant, a matrix (value ×
  variant), or a [`SeqVarDataList`](@ref) if the number of values varies
- "annotation/format/NAME": a matrix (sample × variant) or a `SeqVarDataList`
- "@genotype", "annotation/info/@NAME", "annotation/format/@NAME": the number of values
  of each variant stored in the file

These variables are derived from the others. They can also begin with "\\\$" as in R.
- "#dosage": the number of reference alleles, a matrix (sample × variant) of `UInt8`,
  `0xFF` if an allele is missing
- "#dosage_alt": the number of alternative alleles; "#dosage_alt2" is the same, but
  missing only if all alleles of the genotype are missing
- "#num_allele": the number of alleles; "#ref", "#alt": the reference allele, and the
  alternative alleles separated by commas
- "#chromosome": the chromosomes run-length encoded, as `(values, lengths)`
- "#chrom_pos", "#chrom_pos_allele": text such as "1:1105366" and "1:1105366_T_C";
  "#chrom_pos2" is "#chrom_pos" with "_1", "_2", ... added to repeated positions
- "#sample_index", "#variant_index": the indices of the selected samples and variants

# Arguments
- `padNA`: if `true`, a variable with at most one value per variant is returned as a
  vector, and filled with missing values for the variants without one
- `tolist`: if `true`, data of variable length are returned as a vector of arrays, one
  for each variant, instead of a `SeqVarDataList`

# Missing values
Numbers are returned as they are stored in the file: a missing integer is
`typemin(Int32)`, and a missing real number is `NaN`. Strings and factors use `missing`
where the file has no value.

# Examples
```jldoctest
julia> f = seqOpen(seqExampleFileName("KG_Phase1"));

julia> seqSetFilter(f; sample_sel=1:4, variant_sel=1:3, verbose=false)

julia> seqGetData(f, "position")
3-element Vector{Int32}:
 16051497
 16059752
 16060301

julia> seqGetData(f, "#dosage")
4×3 Matrix{UInt8}:
 0x02  0x02  0x02
 0x01  0x01  0x02
 0x01  0x01  0x02
 0x01  0x02  0x02

julia> seqClose(f)
```
"""
seqGetData(f::SeqVarGDSFile, name::AbstractString; padNA::Bool=true, tolist::Bool=false) =
    _get_data(f, selection(f), String(name), padNA, tolist)
seqGetData(f::SeqVarGDSFile, names::AbstractVector{<:AbstractString}; kwargs...) =
    Dict{String,Any}(name => seqGetData(f, name; kwargs...) for name in names)

function _get_data(f::SeqVarGDSFile, sel::Selection, name::String, padNA::Bool, tolist::Bool)
    derived = startswith(name, '$') ? "#" * name[2:end] : name
    if haskey(DERIVED, derived)
        return DERIVED[derived](f, sel)
    elseif name in ("variant.id", "position", "allele", "annotation/id", "annotation/qual",
                    "annotation/filter")
        return _get_vector(f, name, sel.variant)
    elseif name == "chromosome"
        out = Vector{String}(undef, length(sel.variant))
        _each_chrom((k, s) -> out[k] = s, chrom_index(f), sel.variant)
        return out
    elseif name == "genotype"
        return read_genotype(f, sel)
    elseif name == "phase"
        n = _node(f, "phase/data", f.nvariant)
        length(n.dim) >= 2 && n.dim[end-1] == f.nsample ||
            throw(DimensionMismatch("Invalid dimension of 'phase/data'"))
        return _read(n, sel.sample, sel.variant)
    elseif name == "sample.id" || startswith(name, "sample.annotation/")
        return _values(_node(f, name, f.nsample), sel.sample)
    elseif name == "@genotype"
        return _get_vector(f, "genotype/@data", sel.variant)
    elseif startswith(name, "annotation/info/@")
        return _get_vector(f, name, sel.variant)
    elseif startswith(name, "annotation/format/@")
        return _get_vector(f, replace(name, "/@" => "/"; count=1) * "/@data", sel.variant)
    elseif startswith(name, "annotation/info/")
        dir, base = rsplit(name, '/'; limit=2)
        return _get_annotation(f, name, "$dir/@$base", sel, false, padNA, tolist)
    elseif startswith(name, "annotation/format/")
        return _get_annotation(f, name * "/data", name * "/@data", sel, true, padNA, tolist)
    end
    throw(ArgumentError("'$name' is not a variable of a SeqArray file, see `seqGetData`"))
end

_get_vector(f, path, variant) = _values(_node(f, path, f.nvariant), variant)

# The selected values of a node, the text of factors, and Int32 for integers of variable
# length, which are 32-bit integers in a VCF file
function _values(n::AbstractGDSObj, sel::Indices...)
    x = _read(n, sel...)
    attr = Dict(get_attr_gdsn(n))
    if get(attr, "R.class", nothing) == "factor"
        levels = get(attr, "R.levels", String[])
        levels isa AbstractVector || (levels = [levels])
        return Union{Missing,String}[checkbounds(Bool, levels, i) ? levels[i] : missing for i in x]
    end
    return n isa GDSVLInt || n isa GDSVLUInt ? convert(Array{Int32}, x) : x
end

# "annotation/info" and "annotation/format"
function _get_annotation(f, path, index_path, sel, by_sample::Bool, padNA::Bool, tolist::Bool)
    node = index_gdsn(f, path)
    has_index = exist_gdsn(f, index_path)
    if has_index
        index = length_index(f, index_path)
        len, pos = values_of(index, sel.variant)
    else
        _node(f, path, f.nvariant)                          # one slice for each variant
        pos = sel.variant
    end
    if by_sample
        length(node.dim) == 2 || throw(DimensionMismatch("Invalid dimension of '$path'"))
        x = _values(_node(f, path, f.nsample; dim=1), sel.sample, pos)
    else
        length(node.dim) <= 2 || throw(DimensionMismatch("Invalid dimension of '$path'"))
        x = _values(node, pos)
        node isa GDSUnsignedBit{1} && (x = map(!iszero, x))         # a flag
    end
    has_index && !(padNA && index.one) || return x
    padNA && index.max <= 1 && ndims(x) == 1 && return _pad(x, len)
    return tolist ? _split(x, len) : SeqVarDataList(len, x)
end

_pad_value(::Type{T}) where {T<:AbstractFloat} = T(NaN)
_pad_value(::Type{T}) where {T<:Signed} = typemin(T)
_pad_value(::Type{T}) where {T<:Unsigned} = typemax(T)
_pad_value(::Type{Bool}) = false
_pad_value(::Type) = missing

# A vector with a value for each variant, from values for those with len == 1 only
function _pad(x::Vector{T}, len::Vector{Int32}) where {T}
    na = _pad_value(T)
    out = Vector{Union{T,typeof(na)}}(undef, length(len))
    k = 0
    for (i, n) in enumerate(len)
        out[i] = n == 0 ? na : x[k+=1]
    end
    return out
end

# The part of each variant
function _split(x::Array, len::Vector{Int32})
    stop = cumsum(Int.(len))
    return [copy(selectdim(x, ndims(x), stop[i]-len[i]+1:stop[i])) for i in eachindex(len)]
end

# ---------------------------------------------------------------------------
# Variables derived from others
# ---------------------------------------------------------------------------

_alleles(f, sel) = _get_vector(f, "allele", sel.variant)

_num_allele(s::String) = isempty(s) ? Int32(0) : Int32(count(==(UInt8(',')), codeunits(s)) + 1)
_ref_allele(s::String) = String(first(eachsplit(s, ','; limit=2)))
function _alt_allele(s::String)
    i = findfirst(',', s)
    return i === nothing ? "" : s[i+1:end]
end

function _chrom_pos(f, sel)
    pos = _get_vector(f, "position", sel.variant)
    out = Vector{String}(undef, length(pos))
    _each_chrom((k, s) -> out[k] = string(s, ':', pos[k]), chrom_index(f), sel.variant)
    return out
end

# Add "_1", "_2", ... to the second, third, ... of equal neighbours
function _number_repeats(x::Vector{String})
    out = copy(x)
    n = 0
    for i in 2:length(x)
        n = x[i] == x[i-1] ? n + 1 : 0
        n > 0 && (out[i] = string(x[i], '_', n))
    end
    return out
end

function _chrom_rle(f, sel)
    values, lengths = String[], Int[]
    _each_chrom(chrom_index(f), sel.variant) do _, s
        if isempty(values) || s != values[end]
            push!(values, s)
            push!(lengths, 0)
        end
        lengths[end] += 1
    end
    return (; values, lengths)
end

const DERIVED = Dict{String,Function}(
    "#dosage" => (f, sel) -> read_dosage(f, sel, RefDosage()),
    "#dosage_alt" => (f, sel) -> read_dosage(f, sel, AltDosage()),
    "#dosage_alt2" => (f, sel) -> read_dosage(f, sel, AltDosage2()),
    "#num_allele" => (f, sel) -> _num_allele.(_alleles(f, sel)),
    "#ref" => (f, sel) -> _ref_allele.(_alleles(f, sel)),
    "#alt" => (f, sel) -> _alt_allele.(_alleles(f, sel)),
    "#chromosome" => _chrom_rle,
    "#chrom_pos" => _chrom_pos,
    "#chrom_pos2" => (f, sel) -> _number_repeats(_chrom_pos(f, sel)),
    "#chrom_pos_allele" => (f, sel) ->
        string.(_chrom_pos(f, sel), '_', replace.(_alleles(f, sel), ',' => '_')),
    "#sample_index" => (f, sel) -> collect(sel.sample),
    "#variant_index" => (f, sel) -> collect(sel.variant))
