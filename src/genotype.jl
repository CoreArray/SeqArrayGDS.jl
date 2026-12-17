# Genotypes and dosages
#
# "genotype/data" has 2 bits for each allele of a sample: 0 is the reference allele, 1
# and 2 are alternative alleles, and 3 is missing. A variant with more alleles has
# several layers of 2 bits, the lowest bits first, and "genotype/@data" has the number
# of layers of each variant. All bits are 1 for a missing allele.

"""The genotypes of a selection, an array (ploidy × sample × variant); `typemax` is missing."""
function read_genotype(f::SeqVarGDSFile, sel::Selection)
    index = length_index(f, "genotype/@data")
    layers, pos = values_of(index, sel.variant)
    raw = _read(index_gdsn(f, "genotype/data"), sel.sample, pos)::Array{UInt8,3}
    if index.one
        for i in eachindex(raw)
            raw[i] = ifelse(raw[i] == 0x03, 0xff, raw[i])
        end
        return raw
    end
    n = maximum(layers; init=Int32(0))
    T = n <= 4 ? UInt8 : n <= 8 ? UInt16 : UInt32
    out = Array{T,3}(undef, f.ploidy, length(sel.sample), length(sel.variant))
    _merge_layers!(out, raw, layers)
    return out
end

function _merge_layers!(out::Array{T,3}, raw::Array{UInt8,3}, layers::Vector{Int32}) where {T}
    m = size(out, 1) * size(out, 2)
    r = 0                                                   # elements of `raw` done
    for (j, n) in enumerate(layers)
        o = (j - 1) * m
        missing_val = n == 0 ? zero(T) : typemax(T) >> (8 * sizeof(T) - 2n)
        for i in 1:m
            g = zero(T)
            for k in 0:n-1
                g |= T(raw[r+k*m+i]) << 2k
            end
            out[o+i] = ifelse(g == missing_val, typemax(T), g)      # no layer: all missing
        end
        r += n * m
    end
    return out
end

# The kinds of dosages: whether an allele is counted, and whether a genotype with some
# missing alleles is missing
abstract type Dosage end
struct RefDosage <: Dosage end
struct AltDosage <: Dosage end
struct AltDosage2 <: Dosage end                             # some alleles can be missing

_counted(::RefDosage, g) = g == 0
_counted(::Dosage, g) = (g != 0) & (g != typemax(g))
_is_missing(::Dosage, nmiss, ploidy) = nmiss > 0
_is_missing(::AltDosage2, nmiss, ploidy) = nmiss == ploidy

# The number of alleles decoded at a time
const GENO_CHUNK = 1 << 20

# Call `fun(part, block)` for parts of the selected variants, where `part` has the indices
# in the selection; `n` is the number of values of a variant
function _each_part(fun, sel::Selection, n::Int)
    step = max(1, GENO_CHUNK ÷ max(1, n))
    for start in 1:step:length(sel.variant)
        part = start:min(start + step - 1, length(sel.variant))
        fun(part, _subset(sel, part))
    end
    return nothing
end

"""The dosages of a selection, a matrix (sample × variant) of `UInt8`; 0xFF is missing."""
function read_dosage(f::SeqVarGDSFile, sel::Selection, kind::Dosage)
    out = Matrix{UInt8}(undef, length(sel.sample), length(sel.variant))
    _each_part(sel, f.ploidy * length(sel.sample)) do part, block
        _count_alleles!(view(out, :, part), read_genotype(f, block), kind, Val(f.ploidy))
    end
    return out
end

function _count_alleles!(out, geno::Array{T,3}, kind::Dosage, ::Val{P}) where {T,P}
    length(geno) == P * length(out) || throw(DimensionMismatch("genotypes and dosages"))
    @inbounds @simd for i in 1:length(out)
        count = nmiss = 0x00
        for p in 1:P
            g = geno[(i-1)*P+p]
            count += _counted(kind, g)
            nmiss += g == typemax(T)
        end
        out[i] = ifelse(_is_missing(kind, nmiss, P), 0xff, count)
    end
    return out
end
