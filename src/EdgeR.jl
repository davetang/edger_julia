# SPDX-License-Identifier: GPL-2.0-or-later

"""
    EdgeR

A Julia port of the Bioconductor package edgeR (empirical analysis of digital
gene expression data), tracking edgeR 5.0.0 / Bioconductor 3.24.

Function names follow edgeR (`glmQLFit`, `normLibSizes`, ...) so the edgeR
User's Guide maps one-to-one; keyword arguments use snake_case because Julia
identifiers cannot contain dots (`prior.count` becomes `prior_count`).

This is an unofficial port; see the README for credits and the licence.
"""
module EdgeR

"""The edgeR release this port tracks and is tested against."""
const EDGER_VERSION = v"5.0.0"

end # module EdgeR
