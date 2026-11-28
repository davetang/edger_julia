# SPDX-License-Identifier: GPL-2.0-or-later
#
# model_matrix against R's model.matrix (test/reference/cases/modelmatrix.R)

let case = "modelmatrix"
    r(name) = ref(case, name)
    d = DataFrame(r("data"))
    d.y = ones(nrow(d))

    @testset "R's model.matrix" begin
        formulas = r("formulas")
        @test length(formulas) == 34
        for (k, f) in enumerate(formulas)
            m = model_matrix(f, d)
            X = r("mm_$(lpad(k, 2, '0'))")
            X isa AbstractVector && (X = reshape(X, :, 1))
            @test names(m) == r("mm_$(lpad(k, 2, '0'))_names")
            @test Matrix(m) == X                # 0/1 indicators and copies: exact
        end
    end

    @testset "levels, input types and errors" begin
        # a categorical vector keeps its level order (R: factor(levels = ...))
        dc = copy(d)
        dc.group = categorical(d.group; levels=["C", "A", "B"])
        @test names(model_matrix("~group", dc)) == ["(Intercept)", "groupA", "groupB"]
        # any table
        @test model_matrix("~ g", (g=["a", "b", "a"],)) == DataFrame("(Intercept)" => ones(3), "gb" => [0.0, 1, 0])
        # a design for the fitting functions: the same as building it by hand
        counts = ref("ql", "counts")
        group = ref("ql", "group")
        y = DGEList(counts; group)
        design = model_matrix("~group", DataFrame(group=group))
        X, Xn = EdgeR.group_design(group)
        @test Matrix(design) == X && names(design) == Xn
        @test glmFit(y; design, dispersion=0.1).coefficients == glmFit(y; design=X, dispersion=0.1).coefficients
        @test_throws ArgumentError model_matrix("~ nope", d)
        @test_throws ArgumentError model_matrix("group", d)
        @test_throws ArgumentError model_matrix("~ group^2", d)
        @test_throws ArgumentError model_matrix("~ log(x)", d)
        @test_throws ArgumentError model_matrix("~ 2 + group", d)
        @test_throws ArgumentError model_matrix("~ (group + batch", d)
        @test_throws ArgumentError model_matrix("~ group", DataFrame(group=["A", "A"]))
        @test_throws ArgumentError model_matrix("~ group", DataFrame(group=categorical(["lo", "hi"]; ordered=true)))
        @test_throws ArgumentError model_matrix("~ group", DataFrame(group=["A", missing]))
    end
end
