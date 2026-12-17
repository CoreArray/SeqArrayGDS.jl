using Distributed

@testset "seqParallel" begin
    count_alt(f) = seqBlockApply(x -> [sum(Int, v) for v in eachcol(x)], f, "#dosage_alt"; as_is="unlist")
    seqOpen(FILES["kg"]) do f
        # in this process
        seqSetFilter(f; variant_sel=1:50, verbose=false)
        @test workers() == [1]
        @test seqParallel(count_alt, f) == count_alt(f)
        @test seqParallel(x -> 1, f; combine="list") == [1]

        pids = addprocs(3; exeflags="--project=$(Base.active_project())")
        try
            seqSetFilter(f; sample_sel=2:3:1000, variant_sel=5:4:19_000, verbose=false)
            n = seqSummary(f).num_variant_sel
            @test seqParallel(count_alt, f) == count_alt(f)
            @test seqParallel(seqAlleleFreq, f) == seqAlleleFreq(f)
            index = seqGetData(f, "#variant_index")
            parts = seqParallel(f -> seqGetData(f, "#variant_index"), f; combine="list")
            @test length(parts) == 3 && reduce(vcat, parts) == index
            @test maximum(length, parts) - minimum(length, parts) <= 1
            @test seqParallel(f -> seqGetData(f, "sample.id"), f; split="by.sample") ==
                seqGetData(f, "sample.id")
            offset = 10                                     # a variable used in the function
            @test seqParallel(f -> seqSummary(f).num_variant_sel + offset, f; combine=+) == n + 3offset
            @test seqParallel(f -> seqSummary(f).num_variant_sel, f; split="none", combine="list") == [n, n, n]
            @test seqParallel(f -> 1, f; combine="none") === nothing
            @test seqParallel(f -> myid(), f; workers=pids[2:3]) == pids[2:3]
            @test_throws RemoteException seqParallel(f -> error("stop"), f)
            # more processes than variants
            seqSetFilter(f; variant_sel=[7, 9], verbose=false)
            @test seqParallel(count_alt, f) == count_alt(f)
        finally
            rmprocs(pids)
        end
        @test_throws ArgumentError seqParallel(count_alt, f; split="unknown")
        @test_throws ArgumentError seqParallel(count_alt, f; combine="unknown")
        @test_throws ArgumentError seqParallel(count_alt, f; workers=Int[])
    end
end
