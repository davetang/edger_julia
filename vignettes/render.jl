# Run the Julia code of a vignette and write each block's output under it,
# as the Julia REPL would show it: what the block prints or logs, then its
# value (unless the block ends with `;`). Output blocks follow an
# `<!-- output -->` line and are replaced on every run. Blocks fenced as
# ```julia norun are shown but not run; ```r blocks are left alone.
#
#   julia --project=. -t auto vignettes/render.jl [vignettes/edgeR-users.md]
#
# SPDX-License-Identifier: GPL-2.0-or-later

using Logging

const OUTPUT_MARK = "<!-- output -->"

"""The ```julia blocks of a Markdown file (without `norun` ones), as strings."""
function julia_blocks(lines)
    blocks = String[]
    i = 1
    while i <= length(lines)
        if strip(lines[i]) == "```julia"
            j = findnext(l -> strip(l) == "```", lines, i + 1)
            push!(blocks, join(lines[i+1:j-1], "\n"))
            i = j
        end
        i += 1
    end
    return blocks
end

function run_block(mod, code, width)
    out = tempname()
    value = nothing
    open(out, "w") do io
        logger = ConsoleLogger(io, Logging.Info)
        value = redirect_stdout(io) do
            with_logger(logger) do
                include_string(mod, code, "vignette")
            end
        end
        if value !== nothing && !endswith(rstrip(code), ";")
            # the block may have loaded the packages that define show
            Base.invokelatest(show, IOContext(io, :limit => true, :displaysize => (24, width), :color => false),
                              MIME("text/plain"), value)
            println(io)
        end
    end
    text = rstrip(read(out, String))
    rm(out)
    return text
end

function render(file; width=92)
    lines = readlines(file)
    # drop the old output blocks
    kept = String[]
    i = 1
    while i <= length(lines)
        if strip(lines[i]) == OUTPUT_MARK
            j = findnext(l -> startswith(strip(l), "```"), lines, i + 1)
            k = findnext(l -> strip(l) == "```", lines, j + 1)
            # also drop the blank line before the mark
            !isempty(kept) && isempty(strip(kept[end])) && pop!(kept)
            i = k + 1
            continue
        end
        push!(kept, lines[i])
        i += 1
    end
    mod = Module(:Vignette)
    Core.eval(mod, :(include(x) = Base.include($mod, x)))
    result = String[]
    i = 1
    while i <= length(kept)
        push!(result, kept[i])
        if strip(kept[i]) == "```julia"
            j = findnext(l -> strip(l) == "```", kept, i + 1)
            append!(result, kept[i+1:j])
            text = run_block(mod, join(kept[i+1:j-1], "\n"), width)
            if !isempty(text)
                push!(result, "", OUTPUT_MARK, "```", split(text, "\n")..., "```")
            end
            i = j
        end
        i += 1
    end
    write(file, join(result, "\n") * "\n")
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    render(isempty(ARGS) ? joinpath(@__DIR__, "edgeR-users.md") : ARGS[1])
end
