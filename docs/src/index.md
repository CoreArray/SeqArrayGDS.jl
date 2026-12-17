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

### Chromosomes, positions and IDs

```@docs
seqSetFilterChrom
seqSetFilterPos
seqSetFilterAnnotID
```

## Reading data

```@docs
seqGetData
SeqVarDataList
```

## Applying functions

```@docs
seqBlockApply
seqApply
seqParallel
```
