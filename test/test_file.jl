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
