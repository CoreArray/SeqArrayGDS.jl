const COMMON = ["sample.id", "variant.id", "position", "chromosome", "allele", "annotation/id",
    "annotation/qual", "annotation/filter", "#num_allele", "#ref", "#alt", "#chrom_pos",
    "#chrom_pos2", "#chrom_pos_allele", "#sample_index", "#variant_index"]
const GENO = ["genotype", "#dosage", "#dosage_alt", "#dosage_alt2"]
const VARS = Dict(
    "kg" => ["sample.annotation/Population", "sample.annotation/Gender", "phase", "@genotype"],
    "ceu" => ["annotation/info/" .* ["AA", "AC", "AN", "DP", "HM2", "HM3", "OR", "GP", "BN", "@AA"];
              "annotation/format/DP"; "sample.annotation/family"; "phase"; "@genotype"],
    "ds" => ["annotation/format/DS"],
    "small" => ["annotation/info/" .* ["NS", "DP", "AF", "AC", "AA", "DB", "VT", "MQ", "CI", "@VT"];
                "annotation/format/" .* ["DP", "GQ", "AD", "HQ", "FT", "@AD"]; "phase"; "@genotype"])
const CASES = ["kg_sub", "ceu_all", "ceu_sub", "ds_all", "ds_sub", "small_all", "small_sub"]

@testset "seqGetData: $case" for case in CASES
    key = first(split(case, '_'))
    with_case(case) do f
        for nm in [COMMON; VARS[key]]
            gold_nm = replace(nm, r"^#" => "\$")
            has_gold(case, gold_nm) || has_gold(case, gold_nm * "@length") || continue
            check(case, gold_nm, seqGetData(f, nm))
            startswith(nm, '#') && @test isequal(seqGetData(f, gold_nm), seqGetData(f, nm))
        end
        values, lengths = seqGetData(f, "#chromosome")
        check(case, "\$chromosome@values", values)
        check(case, "\$chromosome@lengths", lengths)
        key == "ds" && return
        for nm in GENO
            x = seqGetData(f, nm)
            @test eltype(x) === UInt8
            check(case, replace(nm, '#' => '$'), x; na=0xff)
        end
    end
end

@testset "padNA and tolist" begin
    for (case, vars) in ("ceu_all" => ["info/AA", "info/DP"], "ceu_sub" => ["info/AA", "info/DP"],
                         "small_all" => ["info/AA", "info/DP", "format/DP", "format/HQ"],
                         "small_sub" => ["info/AA", "info/DP", "format/DP", "format/HQ"])
        with_case(case) do f
            for nm in "annotation/" .* vars
                check(case, nm * "#nopad", seqGetData(f, nm; padNA=false))
            end
        end
    end
    with_case("small_sub") do f
        n = seqSummary(f).num_variant_sel
        for nm in "annotation/" .* ["info/VT", "info/AF", "format/AD", "format/HQ"]
            x = seqGetData(f, nm; padNA=false)
            y = seqGetData(f, nm; padNA=false, tolist=true)
            @test x isa SeqVarDataList && length(y) == n
            @test size.(y, ndims(x.data)) == x.length
            @test isequal(cat(y...; dims=ndims(x.data)), x.data)
        end
        # two values for each variant
        @test size(seqGetData(f, "annotation/info/CI"; tolist=true)) == (2, n)
        @test seqGetData(f, "annotation/info/DB") isa Vector{Bool}
    end
end

@testset "several variables and errors" begin
    seqOpen(FILES["ceu"]) do f
        seqSetFilter(f; variant_sel=1:10, sample_sel=1:5, verbose=false)
        x = seqGetData(f, ["position", "genotype"])
        @test x["position"] == seqGetData(f, "position") && size(x["genotype"]) == (2, 5, 10)
        @test_throws ArgumentError seqGetData(f, "unknown")
        @test_throws ArgumentError seqGetData(f, "#unknown")
        @test_throws Exception seqGetData(f, "annotation/info/unknown")

        seqSetFilter(f; variant_sel=Int[], verbose=false)
        @test isempty(seqGetData(f, "position")) && isempty(seqGetData(f, "chromosome"))
        @test size(seqGetData(f, "genotype")) == (2, 5, 0)
        @test size(seqGetData(f, "#dosage")) == (5, 0)
        @test isempty(seqGetData(f, "annotation/info/AA"))
        @test size(seqGetData(f, "annotation/format/DP")) == (5, 0)
        seqSetFilter(f; variant_sel=1:4, sample_sel=Int[], verbose=false)
        @test size(seqGetData(f, "genotype")) == (2, 0, 4) && isempty(seqGetData(f, "sample.id"))
        @test size(seqGetData(f, "#dosage")) == (0, 4)
    end
end

# Files made here, for what the example files do not have
function make_file(fn, geno_layers, layers, alleles; chrom=fill("1", length(layers)))
    f = create_gds(fn)
    nv, ns = length(layers), size(geno_layers, 2)
    put_attr_gdsn(root_gdsn(f), "FileFormat", "SEQ_ARRAY")
    put_attr_gdsn(root_gdsn(f), "FileVersion", "v1.0")
    add_gdsn(f, "sample.id", ["s$i" for i in 1:ns])
    add_gdsn(f, "variant.id", Int32.(1:nv); compress="LZMA_RA")
    add_gdsn(f, "position", Int32.(1:nv); compress="LZMA_RA")
    add_gdsn(f, "chromosome", chrom; compress="LZMA_RA")
    add_gdsn(f, "allele", alleles; compress="LZMA_RA")
    g = addfolder_gdsn(f, "genotype")
    add_gdsn(g, "data", geno_layers; storage="bit2", compress="LZMA_RA")
    add_gdsn(g, "@data", UInt8.(layers))
    close_gds(f)
    return fn
end

@testset "many alleles and other ploidies" begin
    mktempdir() do dir
        for ploidy in (1, 2, 3), (top, T) in ((2, UInt8), (254, UInt8), (255, UInt16), (70_000, UInt32))
            ns, nv = 7, 60
            # genotypes up to `top`, missing ones, and a variant without genotypes
            geno = [(s + p + v) % 5 == 0 ? missing : (v % 4 == 0 ? (p * s * v * 7919) % (top + 1) : (s * v + p) % 3)
                    for p in 1:ploidy, s in 1:ns, v in 1:nv]
            geno[1, 1, 8] = top
            geno[:, :, 5] .= missing
            layers = map(1:nv) do v
                v == 5 && return 0
                hi = maximum(skipmissing(geno[:, :, v]); init=0)
                n = 1
                while hi >= 4^n - 1; n += 1; end
                n
            end
            raw = [(ismissing(g) ? 3 : (g >> 2k) & 3) for v in 1:nv for k in 0:layers[v]-1 for g in geno[:, :, v]]
            fn = make_file(joinpath(dir, "p$(ploidy)_$top.gds"), reshape(UInt8.(raw), ploidy, ns, :),
                           layers, fill("A,C", nv))
            seqOpen(fn) do f
                @test seqSummary(f).ploidy == ploidy
                same_geno(x, g) = eltype(x) === T && isequal(x, [ismissing(a) ? typemax(T) : T(a) for a in g])
                @test same_geno(seqGetData(f, "genotype"), geno)
                seqSetFilter(f; sample_sel=[2, 3, 6], variant_sel=[2, 5, 8, 9, 40, 59], verbose=false)
                g = geno[:, [2, 3, 6], [2, 5, 8, 9, 40, 59]]
                @test same_geno(seqGetData(f, "genotype"), g)
                count_of(test) = [(x = g[:, s, v]; any(ismissing, x) ? 0xff : count(test, x))
                                  for s in axes(g, 2), v in axes(g, 3)]
                @test seqGetData(f, "#dosage") == count_of(==(0))
                @test seqGetData(f, "#dosage_alt") == count_of(!=(0))
                @test seqGetData(f, "#dosage_alt2") ==
                    [(x = collect(skipmissing(g[:, s, v])); isempty(x) ? 0xff : count(!=(0), x))
                     for s in axes(g, 2), v in axes(g, 3)]
            end
        end
    end
end

@testset "chromosomes and the number of layers of many variants: $(top)" for top in (1, 2)
    mktempdir() do dir
        nv = 150_000                                       # more than one part is read
        # up to two layers, or 0 and 1 only, kept in bits
        layers = [i % 700 == 0 ? top : i % 991 == 0 || i in 2050:2100 ? 0 : 1 for i in 1:nv]
        chrom = [string((i - 1) ÷ 40_000 + 1) for i in 1:nv]
        chrom[100_000:100_010] .= "X"
        n = sum(layers)
        raw = UInt8[(i * 7919) % 4 for i in 1:2n]
        f = seqOpen(make_file(joinpath(dir, "x.gds"), reshape(raw, 2, 1, n), layers, fill("A", nv); chrom))
        stop = cumsum(layers)
        function expected(v)
            g = [sum(Int(raw[2(stop[v]-layers[v]+k)+p]) << 2k for k in 0:layers[v]-1; init=0) for p in 1:2]
            return [layers[v] == 0 || a == 4^layers[v] - 1 ? 0xff : UInt8(a) for a in g]
        end
        for sel in (1:nv, 69_000:71_500, [1, 2, 990, 991, 992, 1400, 2049, 2050, 2101, 5000, 70_000, 149_999, nv],
                    collect(3:7:nv), collect(2000:2:4200))
            seqSetFilter(f; variant_sel=sel, verbose=false)
            @test seqGetData(f, "chromosome") == chrom[sel]
            @test vec(seqGetData(f, "genotype")) == reduce(vcat, expected.(sel))
            @test seqGetData(f, "@genotype") == layers[sel]
        end
        @test f.index["genotype/@data"].length isa (top == 1 ? BitVector : Vector{UInt8})
        seqResetFilter(f; verbose=false)
        @test seqGetData(f, "#chromosome") ==
            (values=["1", "2", "3", "X", "3", "4"], lengths=[40_000, 40_000, 19_999, 11, 19_990, 30_000])
        seqClose(f)
    end
end

# fixed in SeqArray 1.55.1, which crashed
@testset "variable-length INFO fields in two dimensions" begin
    mktempdir() do dir
        fn = cp(FILES["small"], joinpath(dir, "x.gds"))
        chmod(fn, 0o644)
        nv = 147
        len = Int32[i % 4 == 0 ? 0 : i % 3 for i in 1:nv]
        data = reshape(1.5 .* (1:3sum(len)), 3, :)
        g = open_gds(fn, false)
        info = index_gdsn(g, "annotation/info")
        add_gdsn(info, "XY", data; compress="LZMA_RA")
        put_attr_gdsn(add_gdsn(info, "@XY", len), "R.invisible", nothing)
        close_gds(g)
        stop = cumsum(len)
        part(v) = data[:, stop[v]-len[v]+1:stop[v]]
        seqOpen(fn) do f
            for sel in (1:nv, [2, 3, 4, 10, 40, 41, 100])
                seqSetFilter(f; variant_sel=sel, verbose=false)
                x = seqGetData(f, "annotation/info/XY")
                @test x == SeqVarDataList(len[sel], reduce(hcat, part.(sel)))
                @test seqGetData(f, "annotation/info/XY"; tolist=true) == part.(sel)
                @test seqGetData(f, "annotation/info/@XY") == len[sel]
                @test seqApply(identity, f, "annotation/info/XY"; as_is="list") == part.(sel)
            end
        end
    end
end
