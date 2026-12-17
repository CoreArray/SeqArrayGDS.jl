@testset "chromosomes, positions and IDs: $key" for key in ("ceu", "small")
    case = key * "_filter"
    seqOpen(FILES[key]) do f
        # the samples selected at this point of the reference values
        seqSetFilter(f; sample_sel=gold(case, "chrom_1@samp"), verbose=false)
        chrom, pos = seqGetData(f, "chromosome"), seqGetData(f, "position")
        chroms = unique(chrom)
        set(include; kwargs...) = @test seqSetFilterChrom(f, include; verbose=false, kwargs...) === nothing
        set(chroms[[2, 1]])
        check_filter(f, case, "chrom_1")
        set(nothing; is_num=true)
        check_filter(f, case, "chrom_num")
        set(nothing; is_num=false)
        check_filter(f, case, "chrom_nonnum")
        bp(name) = [isnan(x) ? missing : Int(x) for x in gold(case, name)]
        for _ in 1:2                                        # the positions are known the second time
            set(gold(case, "chrom_rg@chr"); from_bp=bp("chrom_rg@from"), to_bp=bp("chrom_rg@to"))
            check_filter(f, case, "chrom_rg")
        end
        seqSetFilter(f; variant_sel=1:3:length(pos), verbose=false)
        set(chroms[1]; intersect=true)
        check_filter(f, case, "chrom_intersect")
        set(nothing)
        @test length(seqGetData(f, "position")) == length(pos)
        seqResetFilter(f; verbose=false)

        # positions
        na(x) = [s == "<NA>" ? missing : s for s in x]
        q = gold(case, "pos@chr"), gold(case, "pos@pos")
        alleles = na(gold(case, "pos@ref")), na(gold(case, "pos@alt"))
        for multi_pos in (true, false), (name, args) in ("" => q, "_allele" => (q..., alleles...))
            k = "pos_$(Int(multi_pos))$name"
            @test seqSetFilterPos(f, args...; multi_pos, verbose=false) === nothing
            check_filter(f, case, k)
            seqResetFilter(f; verbose=false)
            idx = seqSetFilterPos(f, args...; multi_pos, ret_idx=true, verbose=false)
            check_filter(f, case, k)
            check_index(case, k * "@idx", idx)
        end
        p = gold(case, "pos_sorted@pos")
        for (k, x) in ("pos_sorted" => p, "pos_unsorted" => reverse(p))
            idx = seqSetFilterPos(f, chroms[1], x; ret_idx=true, verbose=false)
            check_filter(f, case, k)
            check_index(case, k * "@idx", idx)
        end
        seqSetFilter(f; variant_sel=1:2:length(pos), verbose=false)
        idx = seqSetFilterPos(f, q...; intersect=true, ret_idx=true, verbose=false)
        check_filter(f, case, "pos_intersect")
        check_index(case, "pos_intersect@idx", idx)
        seqResetFilter(f; verbose=false)
        # all variants are found by their own positions and alleles
        ref, alt = seqGetData(f, "#ref"), seqGetData(f, "#alt")
        idx = seqSetFilterPos(f, chrom, pos, ref, alt; ret_idx=true, verbose=false)
        @test length(seqGetData(f, "position")) == length(pos)
        @test seqGetData(f, "#chrom_pos_allele")[idx] == seqGetData(f, "#chrom_pos_allele")

        # IDs
        id = na(gold(case, "annot@id"))
        @test seqSetFilterAnnotID(f, id; verbose=false) === nothing
        check_filter(f, case, "annot")
        seqResetFilter(f; verbose=false)
        idx = seqSetFilterAnnotID(f, id; ret_idx=true, verbose=false)
        check_filter(f, case, "annot")
        check_index(case, "annot@idx", idx)
        seqSetFilterAnnotID(f, id[1]; verbose=false)
        @test seqGetData(f, "annotation/id") == id[1:1]
    end
end

@testset "chromosomes and positions: errors and other input" begin
    seqOpen(FILES["small"]) do f
        index() = seqGetData(f, "#variant_index")
        chrom, pos = seqGetData(f, "chromosome"), seqGetData(f, "position")
        seqSetFilterChrom(f, 1:2; verbose=false)
        @test index() == findall(in(["1", "2"]), chrom)
        seqSetFilterChrom(f, ["1", "X", "unknown"]; is_num=false, verbose=false)
        @test index() == findall(==("X"), chrom)
        seqSetFilterChrom(f, "unknown"; verbose=false)
        @test isempty(index())
        seqSetFilterChrom(f, 2; from_bp=10_000, verbose=false)
        @test index() == findall((chrom .== "2") .& (pos .>= 10_000))
        # overlapping regions, and one without any position
        seqSetFilterChrom(f, fill(1, 4); from_bp=[5000, 9000, 1, 30_000], to_bp=[10_000, 12_000, 2000, 20_000], verbose=false)
        @test index() == findall((chrom .== "1") .& ((5000 .<= pos .<= 12_000) .| (pos .<= 2000)))
        @test_throws DimensionMismatch seqSetFilterChrom(f, "1"; from_bp=[1, 2])
        @test_throws ArgumentError seqSetFilterChrom(f; from_bp=1, to_bp=3)
        @test_throws ArgumentError seqSetFilterChrom(f, 1.5)

        @test seqSetFilterPos(f, [missing, chrom[9]], [pos[4], pos[9]]; ret_idx=true, verbose=false) == [nothing, 1]
        @test seqSetFilterPos(f, 1, pos[9]; ret_idx=true, verbose=false) == [1]
        @test seqSetFilterPos(f, 1, [missing, pos[9]]; ret_idx=true, verbose=false) == [nothing, 1]
        @test seqSetFilterPos(f, "1", Int[]; ret_idx=true, verbose=false) == []
        @test isempty(index())
        seqResetFilter(f; verbose=false)
        @test_throws DimensionMismatch seqSetFilterPos(f, ["1", "2"], [1, 2, 3])
        @test_throws ArgumentError seqSetFilterPos(f, "1", [1, 2], ["A", "C"])
        @test_throws DimensionMismatch seqSetFilterPos(f, "1", [1, 2], ["A"], ["C"])
        @test_throws ArgumentError seqSetFilterAnnotID(f, [1, 2])
        @test length(index()) == length(pos)
        mktemp() do path, io
            redirect_stdout(() -> seqSetFilterChrom(f, "X"), io)
            redirect_stdout(() -> seqSetFilterPos(f, "1", pos[1]), io)
            redirect_stdout(() -> seqSetFilterAnnotID(f, "unknown"), io)
            close(io)
            @test readlines(path) == "# of selected variants: " .* ["30", "1", "0"]
        end
    end
    @test SeqArrayGDS._same_alleles("A,C,G", "A", "C,G") && SeqArrayGDS._same_alleles("A", "A", missing)
    @test !SeqArrayGDS._same_alleles("A,C", "A", "G") && !SeqArrayGDS._same_alleles("AT,C", "A", "C")
    @test !SeqArrayGDS._same_alleles("A", "A", "")          # as in R
end

@testset "positions in many variants" begin
    mktempdir() do dir
        nv = 200_000                                        # more than one chunk
        chrom = [string((i - 1) ÷ 50_000 + 1) for i in 1:nv]
        pos = Int32[(i - 1) % 50_000 * 10 + 1 for i in 1:nv]
        pos[60_000:60_100] .= reverse(pos[60_000:60_100])   # not sorted
        pos[70_001:70_005] .= pos[70_000]                   # the same position
        chrom[150_000:150_010] .= "1"                       # chromosome 1 again
        fn = make_file(joinpath(dir, "pos.gds"), fill(0x01, 2, 1, nv), ones(Int, nv), fill("A,C", nv); chrom)
        g = open_gds(fn, false)
        delete_gdsn(index_gdsn(g, "position"))
        add_gdsn(g, "position", pos; compress="LZMA_RA")
        close_gds(g)
        seqOpen(fn) do f
            index() = seqGetData(f, "#variant_index")
            for (c, a, b) in ((1, 1, 5000), (2, 99_000, 102_000), (1, 400_000, 600_000), (4, 1, 10^9), (2, 100_000, 200_100))
                want = findall((chrom .== string(c)) .& (a .<= pos .<= b))
                seqSetFilterChrom(f, c; from_bp=a, to_bp=b, verbose=false)
                @test index() == want
                seqSetFilter(f; variant_sel=2:7:nv, verbose=false)
                seqSetFilterChrom(f, c; from_bp=a, to_bp=b, intersect=true, verbose=false)
                @test index() == filter(i -> i % 7 == 2, want)
            end
            # chunks without the positions are not read again: chromosome 4 is in the chunks 3
            # and 4, and its first variants are in the chunk 3
            x = f.position
            x.chunk = 0
            seqSetFilterChrom(f, 4; from_bp=600_000, to_bp=700_000, verbose=false)
            @test x.chunk == 0 && isempty(index())
            seqSetFilterChrom(f, 4; from_bp=1, to_bp=1000, verbose=false)
            @test x.chunk == 3 && index() == 150_011:150_100
            k = [70_000, 60_050, 3, 199_999, 150_003, 70_002]
            idx = seqSetFilterPos(f, chrom[k], pos[k]; ret_idx=true, verbose=false)
            @test index() == [3; 60_050; 70_000:70_005; 150_003; 199_999]
            # the first one at each position, which the variants 3 and 150,003 share
            @test index()[idx] == [70_000, 60_050, 3, 199_999, 3, 70_000]
            @test seqGetData(f, "position")[idx] == pos[k]
            seqSetFilterChrom(f, [1, 2]; verbose=false)
            @test index() == findall(in(["1", "2"]), chrom)
            seqSetFilterChrom(f, [3, 4, 2]; verbose=false)
            @test f.filters[end].variant isa Vector
        end
    end
end
