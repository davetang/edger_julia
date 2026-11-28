# SPDX-License-Identifier: GPL-2.0-or-later
#
# Drawing EdgeR's plots with Makie, loaded with any Makie backend
# (`using CairoMakie`). Each function computes its values with the core
# function of the same name (without `!`), which follows edgeR, and draws
# them as edgeR's R graphics code does: same points, lines, colours and
# labels where Makie allows.

module EdgeRMakieExt

using EdgeR
using EdgeR: MDS
using Makie

# An axis: a given one (labels set on it), or a new one at a figure position
function _axis(target::Makie.Axis; kw...)
    for (k, v) in kw
        setproperty!(target, k, v)
    end
    return target
end
_axis(target::Union{Makie.GridPosition,Makie.GridSubposition}; kw...) = Makie.Axis(target; kw...)

function EdgeR.plotMDS!(target, y; labels=nothing, points::Bool=false, var_explained::Bool=true, color=:black,
                        fontsize=12, markersize=10, kwargs...)
    m = if y isa MDS
        haskey(kwargs, :dim_plot) ? plotMDS(y; dim_plot=kwargs[:dim_plot]) : y
    elseif y isa AbstractMatrix && labels !== nothing
        plotMDS(y; labels, kwargs...)
    else
        plotMDS(y; kwargs...)
    end
    d1, d2 = m.dim_plot
    xlabel = "$(m.axislabel) $d1"
    ylabel = "$(m.axislabel) $d2"
    if var_explained
        xlabel *= " ($(round(Int, 100 * m.var_explained[d1]))%)"
        ylabel *= " ($(round(Int, 100 * m.var_explained[d2]))%)"
    end
    ax = _axis(target; xlabel, ylabel)
    if points
        scatter!(ax, m.x, m.y; color, markersize)
    else
        text!(ax, m.x, m.y; text=labels === nothing ? m.labels : string.(collect(labels)), align=(:center, :center),
              color, fontsize)
        # room for the labels at the edges
        ax.xautolimitmargin = (0.12, 0.12)
        ax.yautolimitmargin = (0.08, 0.08)
    end
    return m
end

# limma's plotWithHighlights: background points, and the other status
# values highlighted (for test results, 1 up in red and -1 down in blue)
function _highlights!(ax, x, y, status)
    if status === nothing || all(ismissing, status)
        scatter!(ax, x, y; color=:black, markersize=3)
        return nothing
    end
    s = collect(status)
    vals = unique(skipmissing(s))
    if all(v -> v isa Integer && v in (-1, 0, 1), vals)
        bg, hl = 0, [(1, "Up", :red), (-1, "Down", :blue)]
    else
        bg = argmax(v -> count(isequal(v), s), vals)                # the most frequent
        others = filter(!isequal(bg), vals)
        palette = Makie.wong_colors()
        hl = [(v, string(v), palette[mod1(k, length(palette))]) for (k, v) in enumerate(others)]
    end
    isbg = [ismissing(v) || isequal(v, bg) for v in s]
    scatter!(ax, x[isbg], y[isbg]; color=:black, markersize=3)
    shown = false
    for (v, label, color) in hl
        i = [isequal(t, v) for t in s]
        any(i) || continue
        scatter!(ax, x[i], y[i]; color, markersize=6, label)
        shown = true
    end
    shown && axislegend(ax; position=:rt)
    return nothing
end

function EdgeR.plotMD!(target, object; kwargs...)
    v = plotMD(object; kwargs...)
    ax = _axis(target; xlabel=v.xlab, ylabel=v.ylab, title=string(something(v.main, "")))
    _highlights!(ax, v.x, v.y, v.status)
    return v
end

function EdgeR.plotBCV!(target, y)
    v = plotBCV(y)
    ax = _axis(target; xlabel=v.xlab, ylabel=v.ylab)
    v.tagwise === nothing || scatter!(ax, v.A, v.tagwise; color=:black, markersize=3, label="Tagwise")
    v.common === nothing || hlines!(ax, v.common; color=:red, linewidth=2, label="Common")
    if v.trended !== nothing
        o = sortperm(v.A)
        lines!(ax, v.A[o], v.trended[o]; color=:blue, linewidth=2, label="Trend")
    end
    axislegend(ax; position=:rt)
    return v
end

function EdgeR.plotQLDisp!(target, fit)
    v = plotQLDisp(fit)
    ax = _axis(target; xlabel=v.xlab, ylabel=v.ylab)
    scatter!(ax, v.x, v.y; color=:black, markersize=3, label="Raw")
    scatter!(ax, v.x, v.squeezed; color=:red, markersize=3, label="Squeezed")
    if v.trend isa Real
        hlines!(ax, v.trend; color=:blue, linewidth=2, label="Trend")
    else
        o = sortperm(v.x)
        lines!(ax, v.x[o], v.trend[o]; color=:blue, linewidth=2, label="Trend")
    end
    axislegend(ax; position=:rt)
    return v
end

function EdgeR.plotSmear!(target, object; kwargs...)
    v = plotSmear(object; kwargs...)
    ax = _axis(target; xlabel=v.xlab, ylabel=v.ylab)
    low = v.w .| v.v
    scatter!(ax, v.A, v.M; color=[l ? :orange : :black for l in low], markersize=3)
    isempty(v.de_tags) || scatter!(ax, v.A[v.de_tags], v.M[v.de_tags]; color=:red, markersize=4)
    haskey(v, :lowess) && lines!(ax, v.lowess.x, v.lowess.y; color=:red, linewidth=4)
    return v
end

function _exons!(target, v)
    ax = _axis(target; xlabel=v.xlab, ylabel=v.ylab, title=v.main)
    n = length(v.y)
    scatterlines!(ax, 1:n, v.y; color=:black, markersize=6)
    if v.exon_id !== nothing
        ax.xticks = (1:n, v.exon_id)
        ax.xticklabelrotation = pi / 2
    end
    isempty(v.marked) || scatter!(ax, v.marked, v.y[v.marked]; color=:red, markersize=8 .* v.cex)
    hlines!(ax, 0; color=:black, linestyle=:dash)
    return v
end

EdgeR.plotSpliceDGE!(target, lrt; kwargs...) = _exons!(target, plotSpliceDGE(lrt; kwargs...))
EdgeR.plotSplice!(target, fit; kwargs...) = _exons!(target, plotSplice(fit; kwargs...))

end # module
