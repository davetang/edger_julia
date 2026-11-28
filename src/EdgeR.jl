# SPDX-License-Identifier: GPL-2.0-or-later

"""
    EdgeR

A Julia port of the Bioconductor package edgeR (empirical analysis of digital
gene expression data), tracking edgeR 5.0.0 / Bioconductor 3.24.

Function names follow edgeR (`glmQLFit`, `normLibSizes`, ...) so the edgeR
User's Guide maps one-to-one. Argument and field names are edgeR's with `.`
replaced by `_` (Julia names cannot contain dots): `prior.count` becomes
`prior_count`, `lib.size` becomes `lib_size`, and `refColumn` stays
`refColumn`.

This is an unofficial port; see the README for credits and the licence.
"""
module EdgeR

using CategoricalArrays: CategoricalArray, categorical, droplevels!, isordered, levelcode, levels
using DataFrames: AbstractDataFrame, DataFrame, Not, hcat, insertcols!, names, ncol, nrow, select, select!
import Random
using Logging: NullLogger, with_logger
using PrecompileTools: @compile_workload, @setup_workload
using Zlib_jll: libz
import Downloads
using LinearAlgebra: BLAS, ColumnNorm, I, LAPACK, SymTridiagonal, diag, diagm, eigen, qr, svdvals
using SpecialFunctions: beta_inc, beta_inc_inv, digamma, gamma_inc, gamma_inc_inv, logbeta, loggamma, polygamma, trigamma

export DGEList, getOffset, getNormLibSizes
export cpm, rpkm, addPriorCount, aveLogCPM
export mglmOneGroup, mglmOneWay, mglmLevenberg, designAsFactor
export normLibSizes, calcNormFactors, filterByExpr
export nbinomDeviance, nbinomUnitDeviance, nonEstimable
export DGEGLM, glmFit, predFC, getDispersion
export DGELRT, glmLRT, TopTags, topTags, decideTests, p_adjust
export estimateDisp, estimateGLMCommonDisp, estimateGLMTagwiseDisp, dispCoxReid, dispCoxReidInterpolateTagwise
export adjustedProfileLik, maximizeInterpolant, WLEB, getPriorN, systematicSubset
export locfitByCol, loessByCol, movingAverageByCol
export squeezeVar, fitFDist, fitFDistUnequalDF1, fitFDistRobustly, contrastAsCoef, zscoreT
export glmQLFit, glmQLFTest, glmTreat
export DGEExact, exactTest, exactTestDoubleTail, exactTestByDeviance, exactTestBySmallP, exactTestBetaApprox, binomTest
export estimateCommonDisp, estimateTagwiseDisp, equalizeLibSizes, q2qnbinom, splitIntoGroups, maximizeQuadratic
export condLogLikDerSize, condLogLikDerDelta, commonCondLogLikDerDelta, weightedCondLogLikDerDelta
export estimateGLMTrendedDisp, estimateGLMRobustDisp, dispBinTrend, dispCoxReidPowerTrend, dispCoxReidSplineTrend
export dispPearson, dispDeviance, cutWithMinN
export goodTuring, goodTuringProportions, sumTechReps, thinCounts
export DiffSpliceDGE, diffSpliceDGE, topSpliceDGE, DiffSplice, diffSplice, topSplice
export zscoreNBinom, zscoreDGE, camera, fry, rankSumTestWithCorrelation, roast, mroast, romer, topRomer, propTrueNull
export kegga, goana, topKEGG, topGO, getGeneKEGGLinks, getKEGGPathwayNames, goanaTrend, tricubeMovingAverage
export removeExt, readDGE, featureCounts2DGEList, model_matrix, catchSalmon, catchRSEM, splitGencodeTxNames
export MDS, plotMDS, plotMD, plotBCV, plotQLDisp, maPlot, plotSmear, plotSpliceDGE, plotSplice
export plotMDS!, plotMD!, plotBCV!, plotQLDisp!, plotSmear!, plotSpliceDGE!, plotSplice!

"""The edgeR release this port tracks and is tested against."""
const EDGER_VERSION = v"5.0.0"

include("utils.jl")
include("DGEList.jl")
include("glm_one_group.jl")
include("cpm.jl")
include("normLibSizes.jl")
include("filterByExpr.jl")
include("qr.jl")
include("deviance.jl")
include("glmfit.jl")
include("glmLRT.jl")
include("topTags.jl")
include("rstats.jl")
include("rdist.jl")
include("limma.jl")
include("smoothers.jl")
include("dispersion.jl")
include("ql_weights.jl")
include("glmQLFit.jl")
include("glmTreat.jl")
include("rnmath.jl")
include("classic.jl")
include("trended.jl")
include("utilities.jl")
include("splice.jl")
include("geneset.jl")
include("roast.jl")
include("wallenius.jl")
include("enrichment.jl")
include("modelmatrix.jl")
include("readers.jl")
include("transcripts.jl")
include("plots.jl")
include("precompile.jl")

end # module EdgeR
