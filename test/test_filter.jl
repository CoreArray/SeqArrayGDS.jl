# The indices of the selection, compared with those in R
function check_filter(f, case, key)
    @test seqGetData(f, "#sample_index") == gold(case, key * "@samp")
    @test seqGetData(f, "#variant_index") == gold(case, key * "@var")
end
check_index(case, key, idx) = @test [something(i, Int(NA_INT)) for i in idx] == gold(case, key)

@testset "seqSetFilter: $key" for key in ("ceu", "small")
    case = key * "_filter"
    seqOpen(FILES[key]) do f
        # IDs, some of them unknown
        s = [gold(case, "id@samp_id"); "unknown"]
        v = [gold(case, "id@var_id"); -5]
        @test seqSetFilter(f; sample_id=s, variant_id=v, verbose=false) === nothing
        check_filter(f, case, "id")
        seqResetFilter(f; verbose=false)
        idx = seqSetFilter(f; sample_id=s, variant_id=v, ret_idx=true, verbose=false)
        check_filter(f, case, "id")
        check_index(case, "id@samp_idx", idx.sample_idx)
        check_index(case, "id@var_idx", idx.variant_idx)
        @test seqGetData(f, "sample.id")[idx.sample_idx[1:end-1]] == s[1:end-1]

        # indices that are not sorted, and the actions
        s, v = gold(case, "idx@samp_ii"), gold(case, "idx@var_ii")
        idx = @test_logs (:warn,) (:warn,) seqSetFilter(f; sample_sel=s, variant_sel=v,
                                                        ret_idx=true, verbose=false)
        check_filter(f, case, "idx")
        check_index(case, "idx@samp_idx", idx.sample_idx)
        check_index(case, "idx@var_idx", idx.variant_idx)
        seqSetFilter(f; sample_sel=[3, 1], variant_sel=[true, false, true, true, false],
                     action="intersect", warn=false, verbose=false)
        check_filter(f, case, "idx_intersect")
        seqSetFilter(f; variant_sel=2:3, action="push+intersect", verbose=false)
        check_filter(f, case, "idx_push")
        seqSetFilter(f; action="pop", verbose=false)
        check_filter(f, case, "idx_pop")
    end
end

@testset "ways to select" begin
    seqOpen(FILES["small"]) do f
        for (what, n) in ("sample" => 24, "variant" => 147)
            index() = seqGetData(f, "#$(what)_index")
            set(how, x; kwargs...) =
                seqSetFilter(f; Symbol(what, "_", how) => x, verbose=false, kwargs...)
            want = collect(4:4:20)
            ids = seqGetData(f, what * ".id")[want]
            for sel in (want, 4:4:20, UInt8.(want), in(want).(1:n), BitVector(in(want).(1:n)))
                seqResetFilter(f; verbose=false)
                set("sel", sel)
                @test index() == want
            end
            for sel in ([2, 4], 2:2:4, [false, true, false, true, false])
                seqResetFilter(f; verbose=false)
                set("id", ids)
                @test index() == want
                set("sel", sel; action="intersect")
                @test index() == want[[2, 4]]
            end
            set("sel", want)
            set("id", [ids[3], seqGetData(f, what * ".id")[1]]; action="intersect")
            @test index() == want[[1, 3]]
            set("id", "unknown"; action="intersect")
            @test isempty(index())
            set("sel", 5)
            @test index() == [5]

            # errors do not change the filter
            @test_throws ArgumentError set("sel", [1, n + 1])
            @test_throws ArgumentError set("sel", [0])
            @test_throws DimensionMismatch set("sel", trues(n + 1))
            @test_throws ArgumentError set("sel", [0.5])
            @test_throws ArgumentError set("sel", [1]; action="unknown")
            @test_throws ArgumentError set("sel", [1]; action="push")
            @test_throws ArgumentError set("sel", [1, n + 1]; action="push+set")
            @test_throws ArgumentError set("sel", [1]; Symbol(what, "_id") => ids)
            @test index() == [5] && length(f.filters) == 1
        end
    end
end

@testset "reset, push, pop and get" begin
    seqOpen(FILES["small"]) do f
        nsel() = (s = seqSummary(f); (s.num_sample_sel, s.num_variant_sel))
        seqSetFilter(f; sample_sel=1:5, variant_sel=1:9, verbose=false)
        @test nsel() == (5, 9)
        seqSetFilter(f; variant_sel=[8], verbose=false)      # the samples are kept
        @test nsel() == (5, 1)
        seqResetFilter(f; variant=false, verbose=false)
        @test nsel() == (24, 1)
        seqFilterPush(f)
        seqSetFilter(f; verbose=false)
        @test nsel() == (24, 147)
        seqFilterPop(f)
        @test nsel() == (24, 1)
        @test_throws ArgumentError seqFilterPop(f)
        sel = seqGetFilter(f)
        @test all(sel.sample_sel) && findall(sel.variant_sel) == [8]
        @test length(sel.sample_sel) == 24 && length(sel.variant_sel) == 147
        # the filter can be given back
        seqResetFilter(f; verbose=false)
        seqSetFilter(f; sel..., verbose=false)
        @test nsel() == (24, 1)
        mktemp() do path, io
            redirect_stdout(() -> seqSetFilter(f; variant_sel=1:3), io)
            redirect_stdout(() -> seqResetFilter(f), io)
            close(io)
            @test readlines(path) == ["# of selected variants: 3", "# of selected samples: 24",
                                      "# of selected variants: 147"]
        end
    end
    @test SeqArrayGDS._count_text.([7, 1234, 123456, 1234567]) == ["7", "1,234", "123,456", "1,234,567"]
end
