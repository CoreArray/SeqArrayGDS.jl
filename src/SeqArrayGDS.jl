"""
    SeqArrayGDS

Data manipulation of whole-genome sequencing variants with SeqArray GDS files, in
pure Julia. The functions are named after those of the R/Bioconductor package
SeqArray, e.g. [`seqGetData`](@ref).

A file is opened by [`seqOpen`](@ref). [`seqSetFilter`](@ref) selects samples and
variants, [`seqGetData`](@ref) reads the data of the selection, and
[`seqBlockApply`](@ref) and [`seqApply`](@ref) apply a function to the variants
without loading all of them into memory. [`seqParallel`](@ref) uses several processes.
"""
module SeqArrayGDS

using CoreArrayGDS
import Distributed
import CoreArrayGDS: index_gdsn, ls_gdsn, root_gdsn, exist_gdsn

export SeqVarGDSFile, SeqVarDataList,
    seqOpen, seqClose, seqExampleFileName, seqSummary,
    seqSetFilter, seqResetFilter, seqGetFilter, seqFilterPush, seqFilterPop,
    seqSetFilterChrom, seqSetFilterPos, seqSetFilterAnnotID,
    seqGetData, seqApply, seqBlockApply, seqParallel

include("file.jl")
include("filter.jl")
include("index.jl")
include("getdata.jl")
include("genotype.jl")
include("filter_variant.jl")
include("apply.jl")
include("parallel.jl")

end
