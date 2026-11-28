# SPDX-License-Identifier: GPL-2.0-or-later
#
# A small workload run when the package is precompiled, so that the common
# pipelines are compiled once and cached with the package instead of at the
# first call in every session (about a minute otherwise).

@setup_workload begin
    # 60 genes x 6 libraries in two groups, deterministic counts: genes 1-10
    # up in group B
    counts = [round(Int, (20 + 150 * abs(sin(1.7i + 0.3j))) * (j > 3 && i <= 10 ? 3 : 1)) for i in 1:60, j in 1:6]
    group = ["A", "A", "A", "B", "B", "B"]
    Xg = hcat(ones(6), [0.0, 0, 0, 1, 1, 1])
    X = hcat(Xg, [0.0, 1, 0, 0, 1, 0])          # plus a batch: Levenberg fits
    Xdf = DataFrame(X, ["(Intercept)", "groupB", "batch2"])
    samples = DataFrame(group=group, batch=["1", "2", "1", "1", "2", "1"])
    @compile_workload begin
        with_logger(NullLogger()) do
            model_matrix("~ batch + group", samples)
            for c in (counts, Float64.(counts))
                y = DGEList(c; group)
                y = getindex(y, filterByExpr(y), :; keep_lib_sizes=false)
                y = normLibSizes(y)
                cpm(y; log=true)
                for design in (X, Xdf)
                    yd = estimateDisp(y; design)
                    fit = glmQLFit(yd; design)
                    qlf = glmQLFTest(fit; coef=2)
                    topTags(qlf)
                    decideTests(qlf)
                    glmTreat(fit; coef=2, lfc=1)
                    lrt = glmLRT(glmFit(yd; design); coef=2)
                    topTags(lrt)
                end
                yd = estimateDisp(y)                     # classic mode
                glmQLFit(yd)                             # default design ~group
                topTags(exactTest(yd))
                plotMDS(y)
            end
        end
    end
end
