# SPDX-License-Identifier: GPL-2.0-or-later
#
# The Julia code of the vignette (vignettes/edgeR-users.md) still runs.
# vignettes/render.jl writes its output into the vignette; here the blocks
# only have to run without error.

let file = joinpath(@__DIR__, "..", "vignettes", "edgeR-users.md")
    lines = readlines(file)
    starts = findall(l -> strip(l) == "```julia", lines)
    blocks = [join(lines[i+1:findnext(l -> strip(l) == "```", lines, i + 1)-1], "\n") for i in starts]
    @test length(blocks) >= 15         # the parsing found the code
    mod = Module(:VignetteTest)
    for (k, code) in enumerate(blocks)
        ok = try
            redirect_stdout(devnull) do
                with_logger(() -> include_string(mod, code, "vignette block $k"), NullLogger())
            end
            true
        catch e
            @error "vignette block $k failed" code exception = (e, catch_backtrace())
            false
        end
        @test ok
    end
    # the analysis gave what the text says
    @test Base.invokelatest(() -> Core.eval(mod, :((count(keep), sum(abs.(dt)), size(design)))) == (4550, 133, (6, 4)))
end
