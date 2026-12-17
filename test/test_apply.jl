@testset "seqApply and seqBlockApply: $case" for case in ("kg_sub", "ceu_all", "ceu_sub", "small_all", "small_sub")
    with_case(case) do f
        variants = seqGetData(f, "#variant_index")
        r = seqApply(x -> count(==(1), x), f, "genotype"; as_is="unlist")
        check(case, "apply_n1", r)
        r = seqApply(f, ["genotype", "#num_allele"]; as_is="unlist", var_index="absolute") do i, x, n
            10i + n + count(==(typemax(eltype(x))), x)
        end
        check(case, "apply_idx", r)
        r = seqBlockApply(f, "#dosage_alt"; as_is="unlist", bsize=7) do x
            [sum(a -> a == 0xff ? 0 : Int(a), col) for col in eachcol(x)]
        end
        check(case, "bapply_sum", r)
        r = seqBlockApply(f, ["position", "#num_allele"]; as_is="unlist", var_index="relative", bsize=13) do i, p, n
            [i, length(p), sum(n)]
        end
        check(case, "bapply_idx", r)
        @test seqBlockApply((i, p) -> i, f, "position"; as_is="unlist", var_index="absolute", bsize=10) ==
            variants[1:10:end]
        @test seqGetData(f, "#variant_index") == variants

        # the data of all blocks or variants are those of seqGetData
        for nm in ("genotype", "#dosage", "phase", "position", "chromosome", "annotation/filter", "#chrom_pos")
            x = seqGetData(f, nm)
            for bsize in (1, 10, 100_000)
                y = seqBlockApply(identity, f, nm; as_is="list", bsize)
                @test isequal(cat(y...; dims=ndims(x)), x)
            end
            y = seqApply(identity, f, nm; as_is="list")
            @test length(y) == length(variants)
            @test ndims(x) == 1 ? isequal(y, x) : isequal(stack(y), x)
        end
    end
end

@testset "data of variable length" begin
    with_case("small_sub") do f
        for nm in "annotation/" .* ["info/AF", "info/VT", "format/AD"]
            x = seqGetData(f, nm; tolist=true)
            @test isequal(seqApply(identity, f, nm; as_is="list"), x)
            @test isequal(reduce(vcat, seqBlockApply(identity, f, nm; as_is="list", bsize=9, tolist=true)), x)
        end
    end
end

@testset "the filter and errors in a function" begin
    seqOpen(FILES["small"]) do f
        seqSetFilter(f; sample_sel=2:5, variant_sel=3:2:99, verbose=false)
        seqFilterPush(f)
        all_pos = seqGetData(f, "position")
        @test seqBlockApply(x -> nothing, f, "position") === nothing
        # the filter is that of the block
        r = seqBlockApply(f, "position"; as_is="unlist", bsize=10) do x
            same_block = seqGetData(f, "position") == x && size(seqGetData(f, "#dosage"), 1) == 4
            seqSetFilter(f; variant_sel=1:2, verbose=false)
            same_block
        end
        @test r == trues(5)
        @test seqGetData(f, "position") == all_pos && length(f.filters) == 2
        @test_throws ErrorException seqBlockApply(x -> error("stop"), f, "position")
        @test seqGetData(f, "position") == all_pos && length(f.filters) == 2
        @test seqApply(x -> x / 2, f, "position"; as_is="unlist") isa Vector{Float64}
        @test seqApply(x -> [x, x], f, "position"; as_is="unlist") == repeat(all_pos; inner=2)
        @test_throws ArgumentError seqApply(identity, f, "sample.id")
        @test_throws ArgumentError seqApply(identity, f, "#chromosome")
        @test_throws ArgumentError seqApply(identity, f, "position"; as_is="vector")
        @test_throws ArgumentError seqBlockApply(identity, f, "position"; bsize=0)
        @test_throws ArgumentError seqBlockApply(identity, f, "position"; var_index="first")
        @test_throws ArgumentError seqBlockApply(identity, f, String[])
        seqSetFilter(f; variant_sel=Int[], verbose=false)
        @test seqBlockApply(identity, f, "position"; as_is="list") == []
        @test isempty(seqApply(identity, f, "position"; as_is="unlist"))
    end
end
