# SeqArrayGDS.jl

```@docs
SeqArrayGDS
```

## Files

```@docs
seqOpen
seqClose
seqSummary
seqExampleFileName
seqUnloadNode
SeqVarGDSFile
```

## Selecting samples and variants

```@docs
seqSetFilter
seqResetFilter
seqGetFilter
seqFilterPush
seqFilterPop
```

### Chromosomes, positions, IDs and frequencies

```@docs
seqSetFilterChrom
seqSetFilterPos
seqSetFilterAnnotID
seqSetFilterCond
```

## Reading data

```@docs
seqGetData
SeqVarDataList
```

## Allele frequencies and missing rates

```@docs
seqAlleleFreq
seqAlleleCount
seqMissing
seqGetAF_AC_Missing
```

## Applying functions

```@docs
seqBlockApply
seqApply
seqParallel
```
