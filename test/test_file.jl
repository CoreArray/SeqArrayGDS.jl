@testset "files" begin
    f = seqOpen(seqExampleFileName())
    s = seqSummary(f)
    @test (s.ploidy, s.num_sample, s.num_variant) == (2, 90, 1348)
    @test "AA" in s.info && !any(startswith("@"), s.info) && s.format == ["DP"]
    @test s.sample_annot == ["family"]
    @test ls_gdsn(f) == ls_gdsn(f.gds) && exist_gdsn(f, "genotype/data")
    @test read_gdsn(index_gdsn(f, "variant.id")) == seqGetData(f, "variant.id")
    @test startswith(sprint(show, MIME("text/plain"), f), "SeqArray File: ")
    @test repr(f) == "SeqVarGDSFile($(repr(seqExampleFileName())))"
    seqClose(f)
    seqClose(f)
    @test_throws Exception seqGetData(f, "position")
    @test isempty(showfile_gds()) || showfile_gds() == [joinpath(DATA, "golden.gds")]

    @test_throws ArgumentError seqExampleFileName("unknown")
    @test_throws ArgumentError seqOpen(joinpath(DATA, "golden.gds"))        # not a SeqArray file
    mktempdir() do dir
        for (attr, value) in ("FileFormat" => "SNP_ARRAY", "FileVersion" => "v9")
            fn = cp(FILES["small"], joinpath(dir, "x.gds"); force=true)
            chmod(fn, 0o644)
            g = open_gds(fn, false)
            put_attr_gdsn(root_gdsn(g), attr, value)
            close_gds(g)
            @test_throws ArgumentError seqOpen(fn)
        end
    end
    @test isempty(filter(!endswith("golden.gds"), showfile_gds()))          # closed after an error
end

@testset "seqUnloadNode" begin
    seqOpen(FILES["ceu"]) do f
        # whether the data decompressed last are kept for a node
        loaded(path) = (n = index_gdsn(f, path); haskey(n.blocks.readers, n.data_id))
        seqSetFilter(f; variant_sel=3:2:900, sample_sel=1:2:90, verbose=false)
        x = seqGetData(f, ["annotation/info/AA", "genotype", "annotation/format/DP", "position"])
        seqSetFilterChrom(f, 1; from_bp=1, to_bp=10^8, verbose=false)
        seqSetFilter(f; variant_sel=3:2:900, verbose=false)
        @test haskey(f.index, "annotation/info/@AA") && loaded("annotation/info/AA")
        @test haskey(f.index, "genotype/@data") && f.position !== nothing

        @test seqUnloadNode(f, "annotation/info/AA") === nothing
        @test !haskey(f.index, "annotation/info/@AA") && !loaded("annotation/info/AA")
        @test haskey(f.index, "genotype/@data") && loaded("genotype/data")
        seqUnloadNode(f, [index_gdsn(f, "genotype"), "annotation/format/DP", "position"])
        @test isempty(f.index) && f.position === nothing
        @test !any(loaded, ["genotype/data", "annotation/format/DP/data", "position"])
        seqUnloadNode(f, "annotation/info/@AA")           # unloaded already
        @test isequal(seqGetData(f, collect(keys(x))), x)  # read again

        @test_throws ArgumentError seqUnloadNode(f, "annotation")
        @test_throws ArgumentError seqUnloadNode(f, 1)
        @test_throws Exception seqUnloadNode(f, "unknown")
        seqOpen(FILES["small"]) do g
            @test_throws ArgumentError seqUnloadNode(f, index_gdsn(g, "position"))
        end
    end
end
