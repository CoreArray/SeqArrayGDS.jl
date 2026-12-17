# Working in several processes

"""
    seqParallel(fun, file; split="by.variant", combine="unlist", workers=Distributed.workers())

Call `fun(f)` in each of several processes, where `f` is the file opened again in that
process with a part of the selection of `file`. The processes are the workers of Julia,
started by `Distributed.addprocs`; without any, `fun(file)` is called in this process.

`fun` can use the variables around it. Packages that it needs have to be loaded in all
processes, e.g. by `@everywhere using Statistics`.

# Arguments
- `split`: `"by.variant"` or `"by.sample"` divides the selected variants or samples into
  parts of about the same size, one for each process; with `"none"`, all processes have
  the whole selection
- `combine`: `"unlist"` concatenates the results, `"list"` returns a vector of them,
  and `"none"` returns `nothing`; a function of two results combines them one by one,
  e.g. `+`

# Examples
```julia
using Distributed, SeqArrayGDS
addprocs(4)
f = seqOpen(seqExampleFileName("KG_Phase1"))

# the number of alternative alleles of each variant
n = seqParallel(f) do f
    seqBlockApply(x -> [sum(Int, v) for v in eachcol(x)], f, "#dosage_alt"; as_is="unlist")
end
```
"""
function seqParallel(fun::Function, f::SeqVarGDSFile; split::AbstractString="by.variant",
                     combine::Union{AbstractString,Function}="unlist",
                     workers::AbstractVector{<:Integer}=Distributed.workers())
    split in ("by.variant", "by.sample", "none") ||
        throw(ArgumentError("`split` should be \"by.variant\", \"by.sample\" or \"none\""))
    combine isa Function || combine in ("unlist", "list", "none") ||
        throw(ArgumentError("`combine` should be \"unlist\", \"list\", \"none\" or a function"))
    isempty(workers) && throw(ArgumentError("No worker is given"))

    if workers == [Distributed.myid()]
        res = Any[fun(f)]
    else
        # in Main, as `fun` was probably defined there and uses the names of this package
        Distributed.remotecall_eval(Main, workers, :(using SeqArrayGDS))
        filename, sel = abspath(f.gds.filename), selection(f)
        calls = map(enumerate(workers)) do (i, w)
            part = _split_selection(sel, split, i, length(workers))
            Distributed.remotecall(_run_part, w, fun, filename, part)
        end
        res = Any[fetch(c) for c in calls]
    end
    combine isa Function && return reduce(combine, res)
    return _finish(res, combine)
end

# In a worker
function _run_part(fun, filename, sel::Selection)
    seqOpen(filename) do f
        f.filters[end] = sel
        fun(f)
    end
end

# The i-th of n parts of a selection
function _split_selection(sel::Selection, split, i::Int, n::Int)
    part(x) = _compact(collect(x[length(x) * (i - 1) ÷ n + 1:length(x) * i ÷ n]))
    split == "by.variant" && return Selection(sel.sample, part(sel.variant))
    split == "by.sample" && return Selection(part(sel.sample), sel.variant)
    return sel
end
