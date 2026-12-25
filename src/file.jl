# SeqArray files

"""Indices of selected samples or variants, in ascending order without duplicates."""
const Indices = Union{UnitRange{Int},Vector{Int}}

"""The selected samples and variants. The indices are never changed in place."""
struct Selection
    sample::Indices
    variant::Indices
end

"""
A SeqArray GDS file, opened by [`seqOpen`](@ref).

The GDS file itself is the field `gds`. The functions `index_gdsn`, `ls_gdsn`,
`root_gdsn` and `exist_gdsn` of CoreArrayGDS can be used with a `SeqVarGDSFile` too.
"""
mutable struct SeqVarGDSFile
    gds::GDSFile
    ploidy::Int
    nsample::Int                        # of the file, not of the selection
    nvariant::Int
    filters::Vector{Selection}          # a stack, the last one is used
    index::Dict{String,Any}             # LengthIndex by path, once they are needed
    chrom::Any                          # ChromIndex, once it is needed
    position::Any                       # PositionIndex, once it is needed
end

# ---------------------------------------------------------------------------
# Open and close
# ---------------------------------------------------------------------------

"""
    seqOpen(filename, readonly=true) -> SeqVarGDSFile
    seqOpen(fun, filename, readonly=true)

Open a SeqArray GDS file. All samples and variants are selected, see
[`seqSetFilter`](@ref). The second method closes the file after calling `fun` with it.

A file should not be read by several threads at the same time; open it once in each of
them instead.

# Examples
```jldoctest
julia> seqOpen(seqExampleFileName("KG_Phase1")) do f
           length(seqGetData(f, "sample.id"))
       end
1092
```
"""
function seqOpen(filename::AbstractString, readonly::Bool=true)
    gds = open_gds(filename, readonly)
    try
        return _seq_file(gds)
    catch
        close_gds(gds)
        rethrow()
    end
end

function seqOpen(fun::Function, filename::AbstractString, readonly::Bool=true)
    f = seqOpen(filename, readonly)
    try
        return fun(f)
    finally
        seqClose(f)
    end
end

function _seq_file(gds::GDSFile)
    attr = Dict(get_attr_gdsn(root_gdsn(gds)))
    format = get(attr, "FileFormat", "SEQ_ARRAY")
    format == "SNP_ARRAY" &&
        throw(ArgumentError("'$(gds.filename)' is a SNP GDS file, not a SeqArray GDS file"))
    format == "SEQ_ARRAY" && exist_gdsn(gds, "sample.id") && exist_gdsn(gds, "variant.id") ||
        throw(ArgumentError("'$(gds.filename)' is not a SeqArray GDS file"))
    version = get(attr, "FileVersion", "v1.0")
    version == "v1.0" ||
        throw(ArgumentError("Invalid FileVersion '$version' (should be v1.0)"))

    nsample = prod(index_gdsn(gds, "sample.id").dim)
    nvariant = prod(index_gdsn(gds, "variant.id").dim)
    ploidy = 2
    if exist_gdsn(gds, "genotype/data")
        dim = index_gdsn(gds, "genotype/data").dim
        length(dim) == 3 && dim[2] == nsample ||
            throw(DimensionMismatch("Invalid dimension of 'genotype/data'"))
        ploidy = dim[1]
    end
    return SeqVarGDSFile(gds, ploidy, nsample, nvariant,
        [Selection(1:nsample, 1:nvariant)], Dict{String,Any}(), nothing, nothing)
end

"""
    seqClose(file)

Close a SeqArray GDS file. Closing a file twice is not an error.
"""
function seqClose(f::SeqVarGDSFile)
    empty!(f.index)
    f.chrom = f.position = nothing
    close_gds(f.gds)
    return nothing
end

"""
    seqUnloadNode(file, node)

Release the memory used by variables that have been read: the data decompressed last,
and the index of a variable that [`seqGetData`](@ref) keeps, e.g. "annotation/info/@AA"
for "annotation/info/AA". They are read again when they are needed.

`node` is the name of a variable, a node of the file, or a vector of them. A variable is
unloaded with its index, and a folder such as "genotype" or "annotation/format/DP" with
its "data" and "@data".

# Examples
```jldoctest
julia> f = seqOpen(seqExampleFileName("gds"));

julia> x = seqGetData(f, "annotation/info/AA");

julia> seqUnloadNode(f, ["annotation/info/AA", "genotype"])

julia> isequal(seqGetData(f, "annotation/info/AA"), x)      # read again
true

julia> seqClose(f)
```
"""
function seqUnloadNode(f::SeqVarGDSFile, node)
    paths = String[]
    for nd in (node isa AbstractVector ? node : [node])
        n = nd isa AbstractString ? index_gdsn(f, nd) : nd isa AbstractGDSObj ? nd :
            throw(ArgumentError("`node` should have the names of variables or nodes of the file"))
        _root(n) === root_gdsn(f) || throw(ArgumentError("'$(name_gdsn(n, true))' is not a node of the file"))
        path = lstrip(name_gdsn(n, true), '/')
        if n isa CoreArrayGDS.AbstractGDSFolder
            exist_gdsn(f, path * "/data") ||
                throw(ArgumentError("A folder without 'data' cannot be unloaded: '$path'"))
            path *= "/data"
        end
        k = something(findlast('/', path), 0)
        dir, name = path[1:k], lstrip(path[k+1:end], '@')
        for p in (dir * name, dir * "@" * name)
            exist_gdsn(f, p) && push!(paths, p)
        end
    end
    for p in unique!(paths)
        delete!(f.index, p)
        p == "position" && (f.position = nothing)
        unload_gdsn(index_gdsn(f, p))
    end
    return nothing
end

function _root(n::AbstractGDSObj)
    while n.parent !== nothing
        n = n.parent
    end
    return n
end

# The functions of CoreArrayGDS for the nodes of a file
index_gdsn(f::SeqVarGDSFile, args...) = index_gdsn(f.gds, args...)
ls_gdsn(f::SeqVarGDSFile, args...) = ls_gdsn(f.gds, args...)
exist_gdsn(f::SeqVarGDSFile, path::AbstractString) = exist_gdsn(f.gds, path)
root_gdsn(f::SeqVarGDSFile) = root_gdsn(f.gds)

# ---------------------------------------------------------------------------
# Information
# ---------------------------------------------------------------------------

"""
    seqExampleFileName(type="gds")

The path of an example file: `"gds"` (90 samples and 1348 variants of exomes),
`"KG_Phase1"` (1092 samples and 19773 variants of chromosome 22, from the 1000
Genomes Project) or `"dosage"` (imputed dosages).
"""
function seqExampleFileName(type::AbstractString="gds")
    files = Dict("gds" => "CEU_Exon.gds", "dosage" => "Imputed_dosages.gds",
                 "KG_Phase1" => "1KG_phase1_release_v3_chr22.gds")
    haskey(files, type) ||
        throw(ArgumentError("`type` should be one of $(join(repr.(sort!(collect(keys(files)))), ", "))"))
    return joinpath(pkgdir(SeqArrayGDS), "demo", "data", files[type])
end

"""
    seqSummary(file) -> NamedTuple

Summary of a SeqArray file: its name, the ploidy, the numbers of samples and variants
in the file (`num_sample`, `num_variant`) and in the selection (`num_sample_sel`,
`num_variant_sel`), and the names of the variables in "annotation/info",
"annotation/format" and "sample.annotation".

# Examples
```jldoctest
julia> f = seqOpen(seqExampleFileName("KG_Phase1"));

julia> seqSetFilter(f; sample_sel=1:10, verbose=false)

julia> s = seqSummary(f);

julia> s.ploidy, s.num_sample, s.num_sample_sel, s.num_variant
(2, 1092, 10, 19773)

julia> seqClose(f)
```
"""
function seqSummary(f::SeqVarGDSFile)
    names(path) = exist_gdsn(f, path) ?
        filter(!startswith("@"), ls_gdsn(index_gdsn(f, path))) : String[]
    sel = selection(f)
    return (filename = f.gds.filename, ploidy = f.ploidy,
            num_sample = f.nsample, num_variant = f.nvariant,
            num_sample_sel = length(sel.sample), num_variant_sel = length(sel.variant),
            info = names("annotation/info"), format = names("annotation/format"),
            sample_annot = names("sample.annotation"))
end

Base.show(io::IO, f::SeqVarGDSFile) = print(io, "SeqVarGDSFile(", repr(f.gds.filename), ")")
function Base.show(io::IO, ::MIME"text/plain", f::SeqVarGDSFile)
    printstyled(io, "SeqArray "; bold=true)
    show(io, f.gds)
end
