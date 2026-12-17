# Reading the selected part of a node, and the indices of variable-length data and
# of chromosomes

# The elements of a node that are selected by the indices of the last dimensions; the
# dimensions before them are read in full
function _read(n::AbstractGDSObj, last::Indices...)
    sel = (map(d -> 1:d, n.dim[1:end-length(last)])..., last...)
    all(s -> s isa UnitRange, sel) &&
        return read_gdsn(n, collect(Int, first.(sel)), collect(Int, length.(sel)))
    return readex_gdsn(n, sel)
end

# The node at a path, after checking the size of a dimension (the last one by default)
function _node(f::SeqVarGDSFile, path::AbstractString, size::Int; dim::Int=0)
    n = index_gdsn(f, path)
    d = n isa CoreArrayGDS.AbstractGDSArray ? n.dim : Int[]
    !isempty(d) && d[dim == 0 ? end : dim] == size ||
        throw(DimensionMismatch("Invalid dimension of '$path'"))
    return n
end

# ---------------------------------------------------------------------------
# Variable-length data
# ---------------------------------------------------------------------------

# The sum of the lengths is kept for each INDEX_STRIDE-th variant.
const INDEX_STRIDE = 1024

"""
The number of values of each variant, for variables whose values are stored one variant
after another, e.g. "annotation/info/@AC" for "annotation/info/AC".
"""
struct LengthIndex{T}
    max::Int                            # the largest number
    one::Bool                           # all variants have one value: `length` is empty
    length::Vector{T}
    before::Vector{Int64}               # values before the variants 1, 1+INDEX_STRIDE, ...
end

function LengthIndex(len::AbstractVector{<:Integer})
    hi = maximum(len; init=0)
    all(==(1), len) && return LengthIndex(1, true, UInt8[], Int64[])
    len = [max(x, zero(x)) for x in len]         # negative values are invalid: no data
    before = Int64[]
    total = Int64(0)
    for (i, n) in enumerate(len)
        (i - 1) % INDEX_STRIDE == 0 && push!(before, total)
        total += n
    end
    return LengthIndex(Int(hi), false, hi <= 255 ? UInt8.(len) : Int32.(len), before)
end

"""The index stored at `path`, which is read on the first use."""
length_index(f::SeqVarGDSFile, path::String) =
    get!(() -> LengthIndex(read_gdsn(_node(f, path, f.nvariant))), f.index, path)

# The number of values before the variant `i`
function _values_before(x::LengthIndex, i::Int)
    k = (i - 1) ÷ INDEX_STRIDE
    return x.before[k+1] + sum(Int64, view(x.length, k*INDEX_STRIDE+1:i-1); init=Int64(0))
end

"""
The number of values of each selected variant, and the positions of all these values.
"""
function values_of(x::LengthIndex, variant::Indices)
    x.one && return ones(Int32, length(variant)), variant
    len = Int32.(view(x.length, variant))
    isempty(len) && return len, 1:0
    if variant isa UnitRange
        before = _values_before(x, first(variant))
        return len, Int(before)+1:Int(before + sum(Int64, len))
    end
    pos = Vector{Int}(undef, sum(Int64, len))
    k = 0
    next, before = variant[1], _values_before(x, variant[1])
    for (i, n) in zip(variant, len)
        if i - next > INDEX_STRIDE
            before = _values_before(x, i)
        else
            for j in next:i-1
                before += x.length[j]
            end
        end
        for j in 1:n
            pos[k+=1] = before + j
        end
        next, before = i + 1, before + n
    end
    return len, _compact(pos)
end

# ---------------------------------------------------------------------------
# Chromosomes
# ---------------------------------------------------------------------------

"""The chromosomes of all variants, run-length encoded."""
struct ChromIndex
    value::Vector{String}
    stop::Vector{Int}                   # the last variant of each run
end

function chrom_index(f::SeqVarGDSFile)
    f.chrom === nothing && (f.chrom = _load_chrom(f))
    return f.chrom::ChromIndex
end

function _load_chrom(f::SeqVarGDSFile)
    if exist_gdsn(f, "@chrom_rle_val") && exist_gdsn(f, "@chrom_rle_len")
        value = read_gdsn(index_gdsn(f, "@chrom_rle_val"))
        stop = cumsum(Int.(read_gdsn(index_gdsn(f, "@chrom_rle_len"))))
        length(value) == length(stop) && last(stop, 1) == (f.nvariant > 0 ? [f.nvariant] : Int[]) &&
            return ChromIndex(value, stop)
        @warn "'@chrom_rle_val' and '@chrom_rle_len' do not agree with the variants and are not used"
    end
    n = _node(f, "chromosome", f.nvariant)
    value, stop = String[], Int[]
    for start in 1:65536:f.nvariant
        part = read_gdsn(n, [start], [min(65536, f.nvariant - start + 1)])
        for (i, s) in enumerate(part)
            if isempty(value) || s != value[end]
                push!(value, s)
                push!(stop, 0)
            end
            stop[end] = start + i - 1
        end
    end
    return ChromIndex(value, stop)
end

# Call `fun(k, chromosome)` for the k-th selected variant, k = 1, 2, ...
function _each_chrom(fun, x::ChromIndex, variant::Indices)
    r = 1
    for (k, i) in enumerate(variant)
        x.stop[r] < i && (r = searchsortedfirst(x.stop, i))
        fun(k, x.value[r])
    end
    return nothing
end
