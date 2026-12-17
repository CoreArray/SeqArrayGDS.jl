# Frequencies from sums of dosages can have rounding errors of another order of operations
near(x, g; atol=1e-9) = length(x) == length(g) && all(zip(x, g)) do (a, b)
    isnan(b) ? isnan(a) : isapprox(a, b; rtol=1e-12, atol)
end

@testset "statistics: $case" for case in CASES
    with_case(case) do f
        geno = !startswith(case, "ds")
        check_stat(key, x) = geno ? check(case, key, x) : @test near(x, gold(case, key))
        idxv, alt1 = gold(case, "idxv"), gold(case, "alt1")
        for (key, fun, T) in (("af", seqAlleleFreq, Float64), ("ac", seqAlleleCount, geno ? Int32 : Float64))
            for (name, x) in ("ref" => fun(f), "minor" => fun(f; minor=true), "idx1" => fun(f, 1),
                              "idx1_minor" => fun(f, 1; minor=true), "idxv" => fun(f, idxv),
                              "str" => fun(f, alt1))
                @test x isa Vector{T}
                check_stat(key * "_" * name, x)
            end
            @test isequal(fun(f, 0), fun(f)) && isequal(fun(f, zeros(Int, length(idxv))), fun(f))
            if geno
                x = fun(f, nothing)
                @test x isa Vector{Vector{T}} && length.(x) == seqGetData(f, "#num_allele")
                check(case, key * "_list@length", Int32.(length.(x)))
                check(case, key * "_list@data", reduce(vcat, x))
            else
                @test_throws ArgumentError fun(f, nothing)
            end
        end

        check_stat("miss_var", seqMissing(f))
        check_stat("miss_samp", seqMissing(f, false))
        x = seqMissing(f, missing)
        check_stat("miss_both_var", x.variant)
        check_stat("miss_both_samp", x.sample)

        for minor in (false, true), alt in (false, true)
            x = seqGetAF_AC_Missing(f; minor, alt, ns=true)
            @test keys(x) == (:af, :ac, :miss, :ns)
            for name in (:af, :ac, :miss, :ns)
                check_stat("afm_$(Int(minor))$(Int(alt))@$name", x[name])
            end
            @test isequal(seqGetAF_AC_Missing(f; minor, alt), x[(:af, :ac, :miss)])
        end

        # seqSetFilterCond
        sel = seqGetData(f, ["#sample_index", "#variant_index"])
        seqFilterPush(f)
        @test seqSetFilterCond(f; maf=0.05, mac=2, missing_rate=0.1, verbose=false) === nothing
        @test seqGetData(f, "#variant_index") == gold(case, "cond_1")
        @test seqGetData(f, "#sample_index") == sel["#sample_index"]
        seqFilterPop(f)
        seqFilterPush(f)
        seqSetFilterCond(f; maf=(0.01, 0.3), mac=[1, 40], verbose=false)
        @test seqGetData(f, "#variant_index") == gold(case, "cond_2")
        seqFilterPop(f)
        seqSetFilterCond(f; mac=nothing, verbose=false)     # no limit
        @test seqGetData(f, "#variant_index") == sel["#variant_index"]
    end
end

@testset "statistics of all variants" begin
    seqOpen(FILES["kg"]) do f
        check("kg_all", "af_ref", seqAlleleFreq(f))
        check("kg_all", "ac_idx1", seqAlleleCount(f, 1))
        check("kg_all", "miss_samp", seqMissing(f, false))
        x = seqGetAF_AC_Missing(f; minor=true, ns=true)
        foreach(name -> check("kg_all", "afm_10@$name", x[name]), keys(x))
        mktemp() do path, io
            redirect_stdout(() -> seqSetFilterCond(f; maf=0.05, mac=2, missing_rate=0.1), io)
            redirect_stdout(() -> seqSetFilterCond(f; mac=NaN), io)
            close(io)
            @test readlines(path) == ["# of selected variants: 3,946", "No limit of MAF, MAC or missing rate is given"]
        end
        @test seqGetData(f, "#variant_index") == gold("kg_all", "cond_1")
    end
end

# Compared with the genotypes one by one, for what is not in the reference values
@testset "other ploidies and many alleles" begin
    mktempdir() do dir
        for ploidy in (1, 2, 3), top in (2, 5, 254, 300)
            ns, nv = 301, 40
            layers = top <= 2 ? 1 : top <= 14 ? 2 : top <= 254 ? 4 : 5
            geno = [(s * p + 3v) % 11 == 0 || v == 7 ? missing : (p * s * v * 7919) % (v % 3 == 0 ? top + 1 : 2)
                    for p in 1:ploidy, s in 1:ns, v in 1:nv]
            raw = [(ismissing(g) ? 3 : (g >> 2k) & 3) for v in 1:nv for k in 0:layers-1 for g in geno[:, :, v]]
            nallele = [v % 3 == 0 ? top + 1 : 2 for v in 1:nv]
            allele = [join(string.("A", 1:n), ',') for n in nallele]
            fn = make_file(joinpath(dir, "p$(ploidy)_$top.gds"), reshape(UInt8.(raw), ploidy, ns, :),
                           fill(layers, nv), allele)
            seqOpen(fn) do f
                for sample in (1:ns, 5:7:ns), variant in (1:nv, [2, 3, 7, 30])
                    seqSetFilter(f; sample_sel=sample, variant_sel=variant, verbose=false)
                    g = [collect(skipmissing(geno[:, sample, v])) for v in variant]
                    ac(a) = [isempty(x) || a >= nallele[v] ? NA_INT : Int32(count(==(a), x)) for (x, v) in zip(g, variant)]
                    af(a) = [isempty(x) || a >= nallele[v] ? NaN : count(==(a), x) / length(x) for (x, v) in zip(g, variant)]
                    for a in (0, 1, 2, top, top + 1)
                        @test seqAlleleCount(f, a) == ac(a)
                        @test isequal(seqAlleleFreq(f, a), af(a))
                        @test isequal(seqAlleleFreq(f, fill("A$(a + 1)", length(variant))), af(a))
                        @test seqAlleleCount(f, a; minor=true) ==
                            [n == NA_INT ? n : min(n, length(x) - n) for (n, x) in zip(ac(a), g)]
                    end
                    @test seqAlleleCount(f, nothing) ==
                        [[count(==(a), x) for a in 0:nallele[v]-1] for (x, v) in zip(g, variant)]
                    @test seqMissing(f) == [count(ismissing, geno[:, sample, v]) / (ploidy * length(sample)) for v in variant]
                    @test seqMissing(f, false) ==
                        [count(ismissing, geno[:, s, variant]) / (ploidy * length(variant)) for s in sample]
                end
            end
        end
    end
end

@testset "imputed dosages with a varying number of alleles" begin
    mktempdir() do dir
        # 1, 2, 0 and 1 alternative alleles in the file, the third variant has no dosage
        ds = [0.5 1.0 0.25 NaN; 2.0 0.0 NaN NaN; 0.1 NaN 1.0 NaN]
        fn = make_file(joinpath(dir, "ds.gds"), zeros(UInt8, 2, 3, 4), ones(Int, 4), ["A,C", "A,C,G", "A,C", "A,C"])
        g = open_gds(fn, false)
        delete_gdsn(index_gdsn(g, "genotype"))
        node = addfolder_gdsn(addfolder_gdsn(addfolder_gdsn(g, "annotation"), "format"), "DS")
        add_gdsn(node, "data", ds)
        add_gdsn(node, "@data", Int32[1, 2, 0, 1])
        close_gds(g)
        seqOpen(fn) do f
            @test near(seqAlleleFreq(f), [1 - 2.6 / 6, 1 - 2.25 * 2 / 8, NaN, NaN])
            @test near(seqAlleleCount(f), [3.4, 4 - 2.25, NaN, NaN])
            @test near(seqAlleleFreq(f, 1), [2.6 / 6, 1 / 4, NaN, NaN])
            @test near(seqAlleleCount(f, 2), [NaN, 1.25, NaN, NaN])
            @test near(seqAlleleCount(f, ["C", "G", "C", missing]), [2.6, 1.25, NaN, NaN])
            @test near(seqMissing(f), [0, 2 / 6, NaN, 1])
            @test near(seqMissing(f, false), [1, 2, 2] ./ 4)
        end
    end
end

@testset "statistics: errors and empty selections" begin
    seqOpen(FILES["small"]) do f
        n = seqSummary(f).num_variant
        for fun in (seqAlleleFreq, seqAlleleCount)
            @test_throws ArgumentError fun(f, -1)
            @test_throws ArgumentError fun(f, fill(-1, n))
            @test_throws ArgumentError fun(f, "A")
            @test_throws ArgumentError fun(f, zeros(n))
            @test_throws DimensionMismatch fun(f, [0, 1])
        end
        for a in (200, fill("ZZZ", n), fill("", n), fill(missing, n))
            @test all(isnan, seqAlleleFreq(f, a)) && all(==(NA_INT), seqAlleleCount(f, a))
        end
        @test_throws ArgumentError seqSetFilterCond(f; maf=(0.1, 0.2, 0.3), verbose=false)
        # the second variant has no genotypes
        seqSetFilterCond(f; mac=NaN, missing_rate=1, verbose=false)
        @test length(seqGetData(f, "variant.id")) == n
        for limit in ((; mac=0), (; mac=(nothing, 1000)), (; mac=nothing, maf=0), (; mac=nothing, maf=(NaN, 1)))
            seqResetFilter(f; verbose=false)
            seqSetFilterCond(f; limit..., verbose=false)
            @test seqGetData(f, "#variant_index") == [1; 3:n]
        end

        seqSetFilter(f; variant_sel=Int[], verbose=false)
        @test isempty(seqAlleleFreq(f)) && isempty(seqAlleleCount(f)) && isempty(seqMissing(f))
        @test seqAlleleFreq(f, nothing) == [] && all(isempty, seqGetAF_AC_Missing(f; ns=true))
        @test all(isnan, seqMissing(f, false)) && length(seqMissing(f, false)) == 24
        seqSetFilter(f; variant_sel=1:5, sample_sel=Int[], verbose=false)
        @test all(isnan, seqAlleleFreq(f)) && all(==(NA_INT), seqAlleleCount(f)) && isempty(seqMissing(f, false))
    end
end
