# SPDX-License-Identifier: GPL-2.0-or-later
#
# Gene-wise loops run on Julia's threads (foreach_chunk); their results must
# not depend on it. Run the tests with several threads (julia -t 4, or
# JULIA_NUM_THREADS) for this to compare anything.

let
    E = EdgeR
    @testset "foreach_chunk" begin
        hits = zeros(Int, 1003)
        E.foreach_chunk(r -> (hits[r] .+= 1), 1003)
        @test all(==(1), hits)
        E.foreach_chunk(r -> error("never called"), 0)
        @test_throws ArgumentError("bad gene") E.foreach_chunk(1000) do r
            500 in r && throw(ArgumentError("bad gene"))
        end
    end

    # Threaded and serial results, compared bit for bit
    function serial_and_threaded(f)
        E._THREADING[] = false
        a = try
            f()
        finally
            E._THREADING[] = true
        end
        return a, f()
    end
    same(f) = ((a, b) = serial_and_threaded(f); isequal(a, b))
    quiet_classic(y) = with_logger(() -> estimateDisp(y), NullLogger())    # "Using classic mode."

    counts = ref("ql", "counts")
    group = ref("ql", "group")
    batch = ref("ql", "batch")
    y = normLibSizes(DGEList(counts; group))
    Xg = EdgeR.group_design(group)[1]
    X = hcat(Xg, [Float64(b == k) for b in batch, k in unique(batch)[2:end]])

    @testset "threaded = serial (nthreads = $(Threads.nthreads()))" begin
        @test same(() -> aveLogCPM(y))
        @test same(() -> (f = glmFit(y; design=Xg, dispersion=0.1); (f.coefficients, f.deviance, f.fitted_values)))
        @test same(() -> (f = glmFit(y; design=X, dispersion=0.1); (f.coefficients, f.deviance, f.iter, f.failed)))
        @test same(() -> (d = estimateDisp(y; design=X); (d.common_dispersion, d.trended_dispersion, d.tagwise_dispersion)))
        yd = estimateDisp(y; design=X)
        @test same(() -> (f = glmQLFit(yd; design=X); (f.s2_post, f.df_prior, f.dispersion)))
        fit = glmQLFit(yd; design=X)
        @test same(() -> glmQLFTest(fit; coef=2:3).table)
        @test same(() -> glmQLFTest(fit; coef=2, lfc=1).table)
        @test same(() -> glmLRT(glmFit(yd; design=X); coef=3).table)
        yc = quiet_classic(y)
        @test same(() -> (d = quiet_classic(y); (d.common_dispersion, d.tagwise_dispersion)))
        @test same(() -> exactTest(yc).table)
        # groups of 3 and 2: the deviance and small-p rejection regions
        ys = quiet_classic(DGEList(ref("classic", "counts")[:, 1:5]; group=ref("classic", "group3")[1:5]))
        @test same(() -> exactTest(ys; rejection_region="deviance").table)
        @test same(() -> exactTest(ys; rejection_region="smallp").table)
    end
end
