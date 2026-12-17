# Most tests compare with data/golden.gds: reference values made by the R package
# SeqArray (1.55.1), with the script tools/make_golden.R of pyseqarray.

using CoreArrayGDS
using SeqArrayGDS
using Test

const DATA = joinpath(@__DIR__, "data")
const FILES = Dict("kg" => seqExampleFileName("KG_Phase1"), "ceu" => seqExampleFileName("gds"),
                   "ds" => seqExampleFileName("dosage"), "small" => joinpath(DATA, "small.gds"))
const GOLD = open_gds(joinpath(DATA, "golden.gds"))

# The reference value of a variable ("/" is "~" in the names of the nodes)
gold_path(case, key) = case * "/" * replace(key, "/" => "~")
has_gold(case, key) = exist_gdsn(GOLD, gold_path(case, key))
gold(case, key) = read_gdsn(index_gdsn(GOLD, gold_path(case, key)))

const NA_INT = typemin(Int32)

# Compare with a reference value; `na` is what stands for NA of an integer in R
same(x, g; na=NA_INT) = size(x) == size(g) && all(zip(x, g)) do (a, b)
    b isa AbstractString ? (ismissing(a) ? b == "<NA>" : a == b) :
    b isa AbstractFloat ? isequal(Float64(a), b) || isapprox(a, b; rtol=1e-12) :
    b == NA_INT ? a == na : a == b
end
check(case, key, x; kwargs...) = @test same(x, gold(case, key); kwargs...)
function check(case, key, x::SeqVarDataList; kwargs...)
    @test same(x.length, gold(case, key * "@length"))
    @test same(x.data, gold(case, key * "@data"); kwargs...)
end

# Open the file of a case and set its filter
function with_case(fun, case)
    seqOpen(FILES[first(split(case, '_'))]) do f
        seqSetFilter(f; sample_sel=gold(case, "sample_sel") .!= 0,
                     variant_sel=gold(case, "variant_sel") .!= 0, verbose=false)
        fun(f)
    end
end

@testset "SeqArrayGDS" begin
    include("test_file.jl")
    include("test_filter.jl")
    include("test_getdata.jl")
    include("test_filter_variant.jl")
    include("test_stats.jl")
    include("test_apply.jl")
    include("test_parallel.jl")
end
close_gds(GOLD)
