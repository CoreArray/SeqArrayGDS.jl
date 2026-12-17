# Allele frequencies, allele counts and missing rates
#
# The formulas are those of SeqArray in C++, in the same order of operations, so that a
# frequency on the limit of a filter is on the same side.

# Imputed dosages of the alternative alleles, used if the file has no genotypes
const DOSAGE_NODE = "annotation/format/DS"

"""
The dosages of a block: the columns `stop[j]+1:stop[j+1]` of `data` belong to the j-th
variant, one for each alternative allele.
"""
struct DosageBlock{A<:Matrix}
    data::A
    stop::Vector{Int}
end

_is_na(x::AbstractFloat) = !isfinite(x)
_is_na(x::Signed) = x == typemin(x)
_is_na(x::Unsigned) = x == typemax(x)

_has_genotype(f::SeqVarGDSFile) = exist_gdsn(f, "genotype/data")

# Call `fun(part, block, data)` for parts of the selected variants, see `_each_part`; the
# data are an array of genotypes or a DosageBlock
function _each_data(fun, f::SeqVarGDSFile)
    sel = selection(f)
    if _has_genotype(f)
        _each_part((part, block) -> fun(part, block, read_genotype(f, block)),
                   sel, f.ploidy * length(sel.sample))
    elseif exist_gdsn(f, DOSAGE_NODE * "/data")
        _each_part(sel, length(sel.sample)) do part, block
            x = _get_annotation(f, DOSAGE_NODE * "/data", DOSAGE_NODE * "/@data", block, true, true, false)
            data = x isa SeqVarDataList ? DosageBlock(x.data, [0; cumsum(Int.(x.length))]) :
                DosageBlock(x, collect(0:length(part)))
            eltype(data.data) <: Real || throw(ArgumentError("'$DOSAGE_NODE' does not have numbers"))
            fun(part, block, data)
        end
    else
        throw(ArgumentError("The file has neither 'genotype/data' nor '$DOSAGE_NODE/data'"))
    end
    return nothing
end

# ---------------------------------------------------------------------------
# One variant
# ---------------------------------------------------------------------------

# The numbers of the allele `a` and of missing alleles in `g[from:to]`. The counts are
# bytes in the inner loop, which the compiler can vectorize.
function _count_allele(g::Array{T}, from::Int, to::Int, a::Int) where {T<:Unsigned}
    na = typemax(T)
    absent = !(0 <= a < na)
    b = absent ? na : T(a)
    count = nmiss = 0
    for start in from:240:to
        n1 = n2 = 0x00
        @inbounds @simd for i in start:min(start + 239, to)
            n1 += g[i] == b
            n2 += g[i] == na
        end
        count += n1
        nmiss += n2
    end
    return absent ? 0 : count, nmiss
end

# The frequency and the count of the allele `a`, the count of the other alleles, and the
# missing rate of the j-th variant; `a` is -1 if the variant does not have the allele.
# Without any data, the first three are NaN.
function _variant_stat(geno::Array{<:Unsigned,3}, j::Int, a::Int, ploidy::Int)
    n = size(geno, 1) * size(geno, 2)
    count, nmiss = _count_allele(geno, (j - 1) * n + 1, j * n, a)
    total = n - nmiss
    total > 0 && a >= 0 || return NaN, NaN, NaN, nmiss / n
    return count / total, Float64(count), Float64(total - count), nmiss / n
end

function _variant_stat(x::DosageBlock, j::Int, a::Int, ploidy::Int)
    ncol = x.stop[j+1] - x.stop[j]
    all_sum, all_num = _sum_dosage(x.data, x.stop[j]+1:x.stop[j+1])
    n = size(x.data, 1) * ncol
    miss = (n - all_num) / n
    if a == 0                                               # what the others leave
        all_num > 0 || return NaN, NaN, NaN, miss
        total = all_num * ploidy / ncol
        return 1 - all_sum * ncol / (all_num * ploidy), total - all_sum, all_sum, miss
    end
    1 <= a <= ncol || return NaN, NaN, NaN, miss
    s, num = _sum_dosage(x.data, x.stop[j]+a:x.stop[j]+a)
    num > 0 || return NaN, NaN, NaN, miss
    return s / (num * ploidy), s, num * ploidy - s, miss
end

# The sum of the dosages in some columns, and the number of those that are not missing
function _sum_dosage(x::Matrix, cols::UnitRange{Int})
    s, n = 0.0, 0
    @inbounds for j in cols, i in axes(x, 1)
        ok = !_is_na(x[i, j])
        s += ifelse(ok, Float64(x[i, j]), 0.0)
        n += ok
    end
    return s, n
end

# ---------------------------------------------------------------------------
# All variants
# ---------------------------------------------------------------------------

# The index of an allele in e.g. "A,C,G", from 0; -1 if it is not one of them
function _allele_index(s::AbstractString, alleles::String)
    isempty(s) || for (i, a) in enumerate(eachsplit(alleles, ','))
        a == s && return i - 1
    end
    return -1
end
_allele_index(i::Integer, alleles::String) = i < _num_allele(alleles) ? Int(i) : -1
_allele_index(::Missing, ::String) = -1

# The index of the allele `ref` of each variant in a block
function _allele_index(f::SeqVarGDSFile, ref, part, block::Selection)
    ref === 0 && return zeros(Int, length(part))
    alleles = _alleles(f, block)
    ref isa Int && return _allele_index.(ref, alleles)
    return _allele_index.(view(ref, part), alleles)
end

function _check_allele(f::SeqVarGDSFile, ref)
    ref isa Integer && return ref >= 0 ? Int(ref) : throw(ArgumentError("`ref_allele` should not be negative"))
    ref isa AbstractVector && all(x -> x === missing || x isa Integer || x isa AbstractString, ref) ||
        throw(ArgumentError("`ref_allele` should be `nothing`, an index, or a vector of indices or alleles"))
    n = length(selection(f).variant)
    length(ref) == n ||
        throw(DimensionMismatch("The length of `ref_allele` ($(length(ref))) should be the number of selected variants ($n)"))
    any(x -> x isa Integer && x < 0, ref) && throw(ArgumentError("`ref_allele` should not be negative"))
    return ref
end

# Call `fun(j, af, ac, missing_rate)` for the j-th selected variant, j = 1, 2, ...
function _each_stat(fun, f::SeqVarGDSFile, ref, minor::Bool, alt::Bool=false)
    ref = _check_allele(f, ref)
    _each_data(f) do part, block, data
        _block_stat(fun, data, first(part), _allele_index(f, ref, part, block), f.ploidy, minor, alt)
    end
end

function _block_stat(fun, data, start::Int, allele::Vector{Int}, ploidy::Int, minor::Bool, alt::Bool)
    for (j, a) in enumerate(allele)
        af, ac, others, miss = _variant_stat(data, j, a, ploidy)
        if alt
            af, ac, others = 1 - af, others, ac
        end
        if minor
            af = af > 0.5 ? 1 - af : af
            ac = min(ac, others)
        end
        fun(start + j - 1, af, ac, miss)
    end
    return nothing
end

# Counts are integers unless they are sums of dosages
_count_type(f::SeqVarGDSFile) = _has_genotype(f) ? Int32 : Float64
_to_count(::Type{Int32}, x::Float64) = isnan(x) ? typemin(Int32) : Int32(x)
_to_count(::Type{Float64}, x::Float64) = x

# The counts of all alleles of each variant, as `fun(counts, number of alleles)`
function _each_allele(fun, f::SeqVarGDSFile)
    _has_genotype(f) || throw(ArgumentError("The file has no 'genotype/data' for `ref_allele=nothing`"))
    out = []
    _each_data(f) do part, block, geno
        n = size(geno, 1) * size(geno, 2)
        for (j, s) in enumerate(_alleles(f, block))
            counts = zeros(Int32, _num_allele(s))
            nmiss = _count_all!(counts, geno, (j - 1) * n + 1, j * n)
            push!(out, fun(counts, n - nmiss))
        end
    end
    return out
end

function _count_all!(counts::Vector{Int32}, geno::Array{T,3}, from::Int, to::Int) where {T}
    if length(counts) <= 4
        nmiss = isempty(counts) ? _count_allele(geno, from, to, -1)[2] : 0
        for a in eachindex(counts)
            counts[a], nmiss = _count_allele(geno, from, to, a - 1)
        end
        return nmiss
    end
    nmiss = 0
    for i in from:to
        g = geno[i]
        g == typemax(T) ? (nmiss += 1) : g < length(counts) && (counts[g+1] += 1)
    end
    return nmiss
end

"""
    seqAlleleFreq(file, ref_allele=0; minor=false)

The allele frequency of each selected variant in the selected samples; `NaN` if all
genotypes are missing, or if the variant does not have the allele.

# Arguments
- `ref_allele`: the allele
  - `0` for the reference allele, `1` for the first alternative allele, and so on
  - a vector with the index of an allele for each selected variant
  - a vector with an allele for each selected variant, e.g. `["A", "GT", missing]`
  - `nothing` for all alleles: the result is a vector with the frequencies of each variant
- `minor`: if `true`, return the frequency of the allele or of all others, whichever is
  smaller

Without "genotype/data" in the file, the dosages of the alternative alleles in
"annotation/format/DS" are used.

# Examples
```jldoctest
julia> f = seqOpen(seqExampleFileName("gds"));

julia> seqSetFilter(f; variant_sel=1:4, verbose=false)

julia> round.(seqAlleleFreq(f); digits=4)
4-element Vector{Float64}:
 0.9649
 0.9906
 0.961
 0.1233

julia> ancestral = seqGetData(f, "annotation/info/AA");

julia> round.(seqAlleleFreq(f, ancestral); digits=4)
4-element Vector{Float64}:
 0.9649
 0.9906
 0.039
 0.8767

julia> seqClose(f)
```
"""
function seqAlleleFreq(f::SeqVarGDSFile, ref_allele=0; minor::Bool=false)
    ref_allele === nothing && return convert(Vector{Vector{Float64}},
        _each_allele((counts, total) -> total > 0 ? counts ./ total : fill(NaN, length(counts)), f))
    out = Vector{Float64}(undef, length(selection(f).variant))
    _each_stat((j, af, ac, miss) -> out[j] = af, f, ref_allele, minor)
    return out
end

"""
    seqAlleleCount(file, ref_allele=0; minor=false)

The allele count of each selected variant in the selected samples, as `Int32`. It is
`typemin(Int32)`, a missing integer, if all genotypes are missing, or if the variant does
not have the allele. With `ref_allele=nothing`, the count is 0 instead.

The arguments are those of [`seqAlleleFreq`](@ref). If dosages are used because the file
has no genotypes, the counts are `Float64` and `NaN` is missing.
"""
function seqAlleleCount(f::SeqVarGDSFile, ref_allele=0; minor::Bool=false)
    ref_allele === nothing &&
        return convert(Vector{Vector{Int32}}, _each_allele((counts, total) -> counts, f))
    T = _count_type(f)
    out = Vector{T}(undef, length(selection(f).variant))
    _each_stat((j, af, ac, miss) -> out[j] = _to_count(T, ac), f, ref_allele, minor)
    return out
end

"""
    seqGetAF_AC_Missing(file; minor=false, alt=false, ns=false) -> NamedTuple

The allele frequency `af`, the allele count `ac` and the missing rate `miss` of each
selected variant, as a `NamedTuple` of vectors. The file is read only once.

# Arguments
- `minor`: if `true`, return the minor allele frequencies and counts
- `alt`: if `true`, return those of all alternative alleles together, instead of the
  reference allele
- `ns`: if `true`, the result also has `ns`, the number of samples without missing genotypes

See [`seqAlleleFreq`](@ref), [`seqAlleleCount`](@ref) and [`seqMissing`](@ref).

# Examples
```jldoctest
julia> f = seqOpen(seqExampleFileName("gds"));

julia> x = seqGetAF_AC_Missing(f; minor=true, ns=true);

julia> keys(x)
(:af, :ac, :miss, :ns)

julia> x.ac[1:4]
4-element Vector{Int32}:
  4
  1
  6
 18

julia> seqClose(f)
```
"""
function seqGetAF_AC_Missing(f::SeqVarGDSFile; minor::Bool=false, alt::Bool=false, ns::Bool=false)
    n, nsample = length(selection(f).variant), length(selection(f).sample)
    T = _count_type(f)
    af, ac, miss = Vector{Float64}(undef, n), Vector{T}(undef, n), Vector{Float64}(undef, n)
    _each_stat(f, 0, minor, alt) do j, x, y, z
        af[j], ac[j], miss[j] = x, _to_count(T, y), z
    end
    ns || return (; af, ac, miss)
    return (; af, ac, miss, ns = _to_count.(Int32, round.(nsample .* (1 .- miss))))
end

"""
    seqMissing(file, per_variant=true)

The missing rates of the genotypes: one for each selected variant if `per_variant` is
`true`, one for each selected sample if it is `false`, or both as `(variant, sample)` if it
is `missing`.

Without "genotype/data" in the file, the dosages in "annotation/format/DS" are used.

# Examples
```jldoctest
julia> f = seqOpen(seqExampleFileName("gds"));

julia> x = seqMissing(f, missing);

julia> length(x.variant), length(x.sample)
(1348, 90)

julia> round.(x.sample[1:3]; digits=4)
3-element Vector{Float64}:
 0.0831
 0.0964
 0.0096

julia> seqClose(f)
```
"""
function seqMissing(f::SeqVarGDSFile, per_variant::Union{Bool,Missing}=true)
    sel = selection(f)
    nv = length(sel.variant)
    variant = Vector{Float64}(undef, per_variant === false ? 0 : nv)
    count = zeros(Int, per_variant === true ? 0 : length(sel.sample))
    _each_data(f) do part, block, data
        per_variant === false || _block_stat((j, af, ac, miss) -> variant[j] = miss, data, first(part),
                                             zeros(Int, length(part)), f.ploidy, false, false)
        per_variant === true || _count_missing!(count, data)
    end
    per_variant === true && return variant
    sample = count ./ (_has_genotype(f) ? f.ploidy * nv : nv)
    return per_variant === false ? sample : (; variant, sample)
end

# Add the number of missing alleles of each sample
function _count_missing!(count::Vector{Int}, geno::Array{T,3}) where {T}
    @inbounds for j in axes(geno, 3), i in axes(geno, 2), p in axes(geno, 1)
        count[i] += geno[p, i, j] == typemax(T)
    end
end

# Add the number of variants for which a sample has a missing dosage
function _count_missing!(count::Vector{Int}, x::DosageBlock)
    for j in 1:length(x.stop)-1, i in eachindex(count)
        count[i] += any(k -> _is_na(x.data[i, k]), x.stop[j]+1:x.stop[j+1])
    end
end

"""
    seqSetFilterCond(file; maf=NaN, mac=1, missing_rate=NaN, verbose=true)

Select variants out of the current selection, by the minor allele frequency, the minor
allele count and the missing rate in the selected samples.

# Arguments
- `maf`: the smallest frequency; with two numbers `(a, b)`, `a <= frequency < b`
- `mac`: the smallest count; with two numbers `(a, b)`, `a <= count < b`
- `missing_rate`: the largest missing rate
- `verbose`: if `true`, print the number of selected variants

`NaN` or `nothing` is no limit. Variants whose genotypes are all missing have no frequency
and are not selected if there is a limit for `maf` or `mac`.

# Examples
```jldoctest
julia> f = seqOpen(seqExampleFileName("KG_Phase1"));

julia> seqSetFilterCond(f; maf=0.05, missing_rate=0.1)
# of selected variants: 3,946

julia> seqClose(f)
```
"""
function seqSetFilterCond(f::SeqVarGDSFile; maf=NaN, mac=1, missing_rate=NaN, verbose::Bool=true)
    maf, mac = _limits(maf, "maf"), _limits(mac, "mac")
    missing_rate = _no_limit(missing_rate) ? Inf : Float64(missing_rate)
    if maf == mac == (-Inf, Inf) && missing_rate == Inf
        verbose && println("No limit of MAF, MAC or missing rate is given")
        return nothing
    end
    keep = falses(length(selection(f).variant))
    _each_stat(f, 0, true) do j, af, ac, miss
        keep[j] = _in_limits(af, maf) && _in_limits(ac, mac) && (missing_rate == Inf || miss <= missing_rate)
    end
    return seqSetFilter(f; variant_sel=keep, action="intersect", verbose)
end

function _limits(x, name)
    x isa Union{Tuple,AbstractVector} || (x = (x,))
    length(x) in (1, 2) || throw(ArgumentError("`$name` should be one or two numbers"))
    low, high = x[1], length(x) == 2 ? x[2] : nothing
    return (_no_limit(low) ? -Inf : Float64(low), _no_limit(high) ? Inf : Float64(high))
end

# NaN is only accepted without limits
_in_limits(x::Float64, (low, high)) = (low == -Inf && high == Inf) || low <= x < high
