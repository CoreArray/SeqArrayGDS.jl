# SeqArrayGDS.jl

[![CI](https://github.com/CoreArray/SeqArrayGDS.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/CoreArray/SeqArrayGDS.jl/actions/workflows/CI.yml)
[![Docs](https://img.shields.io/badge/docs-dev-blue.svg)](https://CoreArray.github.io/SeqArrayGDS.jl/dev)

Data manipulation of whole-genome sequencing variants with **SeqArray GDS files**, the
format of the R/Bioconductor package
[SeqArray](http://bioconductor.org/packages/SeqArray), in pure Julia.

Genotypes and annotations of thousands of individuals are stored in an array-oriented
and compressed manner, and read by blocks, so that the data can be much larger than the
memory. The files are read by
[CoreArrayGDS.jl](https://github.com/CoreArray/CoreArrayGDS.jl); neither R nor a C++
compiler is needed.

v0.2, renamed from `JSeqArray` in Dec 2026 (v0.1 was `JSeqArray`, with a C++ library, for
Julia 0.5). This version reads SeqArray files. Use the R package to create one, e.g. from
a VCF file with `seqVCF2GDS()`.

## Install

It requires Julia >= 1.10. Both packages are not registered yet:

```julia
import Pkg
Pkg.add(url="https://github.com/CoreArray/CoreArrayGDS.jl.git")
Pkg.add(url="https://github.com/CoreArray/SeqArrayGDS.jl.git")
```

## Usage

```julia
using SeqArrayGDS

f = seqOpen(seqExampleFileName("KG_Phase1"))    # chromosome 22 of 1092 samples
f                                               # print the contents of the file

# select samples and variants, by IDs or by indices
seqSetFilter(f; sample_id=["HG00096", "HG00097"], variant_sel=1:1000)
seqGetData(f, "position")
seqGetData(f, "genotype")     # ploidy × sample × variant, 0xFF is missing
seqGetData(f, "#dosage")      # the number of reference alleles, sample × variant
seqResetFilter(f)

# variants in a region with a minor allele frequency >= 0.05
seqSetFilterChrom(f, 22; from_bp=20_000_000, to_bp=30_000_000)
seqSetFilterCond(f; maf=0.05)

seqAlleleFreq(f)              # the frequency of the reference allele of each variant
seqMissing(f, false)          # the missing rate of each sample

# any other function, by blocks of variants: the number of heterozygous samples
seqBlockApply(f, "#dosage"; as_is="unlist") do x
    [count(==(1), g) for g in eachcol(x)]
end

seqClose(f)
```

The same in several processes, each with a part of the variants:

```julia
using Distributed
addprocs(4)
af = seqParallel(seqAlleleFreq, f)
het = seqParallel(f) do f
    seqBlockApply(x -> [count(==(1), g) for g in eachcol(x)], f, "#dosage"; as_is="unlist")
end
```

## Functions

The names are those of the R package.

| Function | |
|:--|:--|
| `seqOpen`, `seqClose` | open and close a file |
| `seqSummary` | the numbers of samples and variants, and the names of annotations |
| `seqUnloadNode` | release the memory of variables that have been read |
| `seqSetFilter`, `seqResetFilter`, `seqGetFilter` | select samples and variants |
| `seqSetFilterChrom`, `seqSetFilterPos`, `seqSetFilterAnnotID` | select variants by chromosomes, positions and alleles, or IDs |
| `seqSetFilterCond` | select variants by allele frequencies, allele counts and missing rates |
| `seqFilterPush`, `seqFilterPop` | save and restore the filter |
| `seqGetData` | read a variable for the selected samples and variants |
| `seqAlleleFreq`, `seqAlleleCount`, `seqMissing` | allele frequencies, allele counts and missing rates |
| `seqGetAF_AC_Missing` | all three, reading the file once |
| `seqBlockApply`, `seqApply` | apply a function to blocks of variants, or to each variant |
| `seqParallel` | use several processes |

See `?seqGetData` for the names of the variables, and the
[documentation](https://corearray.github.io/SeqArrayGDS.jl/dev/) for all functions.

Two tutorials, as Jupyter notebooks with their results:

- [demo/tutorial.ipynb](demo/tutorial.ipynb): reading data, allele frequencies, and
  principal component analysis
- [demo/tutorial_parallel.ipynb](demo/tutorial_parallel.ipynb): the same with several
  processes

Some details differ from R:

- A missing genotype or dosage is `0xFF` in an array of `UInt8`, and a missing integer such
  as an allele count is `typemin(Int32)`.
- Arguments that are `NULL` in R are `nothing`, and `NA` is `missing`.
- Variables derived from others can begin with `#` instead of `$`, e.g. `"#dosage"`, as
  `$` has a meaning in the strings of Julia.
- With several variables, `seqApply` and `seqBlockApply` call `fun(x1, x2, ...)` instead of
  giving the function a list.

## Tests

The results are compared with reference values made by SeqArray 1.55.1, which are the
same as those of the Python package
[pyseqarray](https://github.com/CoreArray/pyseqarray).

## Citation

Zheng X, Gogarten S, Lawrence M, Stilp A, Conomos M, Weir BS, Laurie C, Levine D (2017).
SeqArray -- A storage-efficient high-performance data format for WGS variant calls.
*Bioinformatics*. [DOI: 10.1093/bioinformatics/btx145](http://dx.doi.org/10.1093/bioinformatics/btx145).

## Use of AI

The Julia code was written after the author's SeqArray package with the help of an AI
model (Claude Opus). The tests compare it with SeqArray.

## License

GNU General Public License, version 3: see [`LICENSE`](LICENSE).
