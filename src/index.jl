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
after another, e.g. "annotation/info/@AC" for "annotation/info/AC". The numbers are kept
in bits if they are all 0 or 1, as in SeqArray.
"""
struct LengthIndex{L<:AbstractVector{<:Integer}}
    max::Int                            # the largest number
    one::Bool                           # all variants have one value: `length` is empty
    length::L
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
    stored = hi <= 1 ? BitVector(len .!= 0) : hi <= 255 ? UInt8.(len) : Int32.(len)
    return LengthIndex(Int(hi), false, stored, before)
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

# The variants of the k-th run
_run(x::ChromIndex, k::Int) = (k == 1 ? 1 : x.stop[k-1] + 1):x.stop[k]

# ---------------------------------------------------------------------------
# Positions
# ---------------------------------------------------------------------------

# The positions are read in chunks of this number of variants
const POS_CHUNK = 65536

"""
The smallest and the largest position in each chunk of variants, so that chunks without
the wanted positions are not read again. The positions of the last chunk are kept.
"""
mutable struct PositionIndex
    node::AbstractGDSObj
    low::Vector{Int32}                  # low > high: not known yet
    high::Vector{Int32}
    chunk::Int                          # the chunk in `position`, 0 for none
    position::Vector{Int32}
end

function position_index(f::SeqVarGDSFile)
    if f.position === nothing
        n = cld(f.nvariant, POS_CHUNK)
        f.position = PositionIndex(_node(f, "position", f.nvariant), fill(typemax(Int32), n),
                                   fill(typemin(Int32), n), 0, Int32[])
    end
    return f.position::PositionIndex
end

# The positions of the variants (c-1)*POS_CHUNK+1, ...
function _position_chunk(x::PositionIndex, c::Int)
    if x.chunk != c
        start = (c - 1) * POS_CHUNK + 1
        x.chunk = 0                                         # if reading fails
        x.position = read_gdsn(x.node, [start], [min(POS_CHUNK, x.node.dim[1] - start + 1)])
        x.chunk = c
        x.low[c], x.high[c] = extrema(x.position)
    end
    return x.position
end

"""
Call `fun(i, position)` for each of the variants whose position is in one of the ranges
`from[k]:to[k]`, which are in ascending order and do not overlap.
"""
function each_position(fun, x::PositionIndex, variant::Indices, from::Vector{Int32}, to::Vector{Int32})
    k = 1
    while k <= length(variant)
        c = cld(variant[k], POS_CHUNK)
        stop = searchsortedlast(variant, c * POS_CHUNK)
        x.low[c] > x.high[c] && _position_chunk(x, c)
        r = searchsortedfirst(to, x.low[c])
        r <= length(to) && from[r] <= x.high[c] &&
            _in_ranges(fun, _position_chunk(x, c), (c - 1) * POS_CHUNK, view(variant, k:stop), from, to)
        k = stop + 1
    end
    return nothing
end

function _in_ranges(fun, position::Vector{Int32}, offset::Int, variant, from, to)
    for i in variant
        p = position[i-offset]
        r = searchsortedfirst(to, p)
        r <= length(to) && from[r] <= p && fun(i, p)
    end
    return nothing
end
