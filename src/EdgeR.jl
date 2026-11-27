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

using CategoricalArrays: categorical, droplevels!, levels
using DataFrames: DataFrame, Not, hcat, nrow, select!
using LinearAlgebra: ColumnNorm, I, diag, qr

export DGEList, getOffset, getNormLibSizes
export cpm, rpkm, addPriorCount, aveLogCPM
export mglmOneGroup
export normLibSizes, calcNormFactors, filterByExpr

"""The edgeR release this port tracks and is tested against."""
const EDGER_VERSION = v"5.0.0"

include("utils.jl")
include("DGEList.jl")
include("glm_one_group.jl")
include("cpm.jl")
include("normLibSizes.jl")
include("filterByExpr.jl")

end # module EdgeR
