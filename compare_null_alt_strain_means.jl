# Why GeneNetwork's strain-mean scan gives -logP of 27 to 39 for peptides whose LOD in the animal-level
# "null-grid" scan is far lower.
#
# Three ways to test peptide j against marker i (corrected sample assignments, diet and age as covariates
# in the two animal-level scans):
#
#     null-grid    animals as rows; h2 chosen once per peptide, under the model without the marker
#     alt-grid     animals as rows; h2 chosen again with the marker in the model (likelihood-ratio test)
#     strain means strains as rows; plain regression of the strain mean on genotype, no kinship
#                  (as GeneNetwork's Haley-Knott scan of the strain-mean dataset)
#
# Run from this folder:  julia --project=. -t 12 compare_null_alt_strain_means.jl
using BulkLMM, LinearAlgebra, Statistics, DelimitedFiles
prepared = joinpath(@__DIR__, "data", "prepared")
dims = Dict(String(strip(k, ['"', ' ', '{'])) => parse(Int, strip(v, [' ', '}']))
            for (k, v) in split.(split(read(joinpath(prepared, "dims.json"), String), ","), ":"))
n_animals, n_peptides, n_markers, n_markers_all = dims["animals"], dims["peptides"], dims["markers"], dims["markers_all"]
read_matrix(file, rows, cols) = (A = Array{Float64}(undef, rows, cols); read!(joinpath(prepared, file), A); A)
peptide_levels = read_matrix("pheno.f64", n_animals, n_peptides)
genotypes = read_matrix("geno.f64", n_animals, n_markers)
kinship = calcKinship(read_matrix("geno_all.f64", n_animals, n_markers_all))
animals = readdlm(joinpath(prepared, "animals.csv"), ',', String; skipstart = 1)
strain = animals[:, 2]
diet_and_age = [parse.(Float64, animals[:, 3]) parse.(Float64, animals[:, 4]) ./ 365.25]
markers = readdlm(joinpath(prepared, "markers.csv"), ',', String; skipstart = 1)
peptides = readdlm(joinpath(prepared, "peptides.csv"), ',', String; skipstart = 1)
peptide_name, peptide_symbol = peptides[:, 1], peptides[:, 2]
cis_marker = parse.(Int, peptides[:, 5])
h2_grid = collect(0.0:0.05:0.95)

# ---- Step 1: the two animal-level scans of every peptide ----
seconds_null = @elapsed null_scan = bulkscan(peptide_levels, genotypes, diet_and_age, kinship; method = "null-grid", h2_grid = h2_grid)
seconds_alt = @elapsed alt_scan = bulkscan(peptide_levels, genotypes, diet_and_age, kinship; method = "alt-grid", h2_grid = h2_grid)

# ---- Step 2: strain means, plain regression on genotype ----
strain_list = unique(strain)
members = [findall(==(s), strain) for s in strain_list]
strain_means = reduce(vcat, [mean(peptide_levels[rows, :], dims = 1) for rows in members])
strain_genotypes = genotypes[first.(members), :]
centered(A) = A .- mean(A, dims = 1)
unit(A) = (C = centered(A); C ./ sqrt.(sum(abs2, C, dims = 1)))
strain_r = unit(strain_genotypes)' * unit(strain_means)
strain_lod = -(length(strain_list) / 2) .* log10.(1 .- strain_r .^ 2)

# ---- Step 3: Rob's ten peptides (GeneNetwork search of the strain-mean dataset, 10 December 2026) ----
ten = ["O55060_GHTVVGVEISEIGIR_3", "Q99J99_HIPGAAFFDIDR_3", "Q8C196_ALENNMSLDEIVR_2", "Q64464_QPVLAITDPDIIK_2", "P04223_GLPEPLTLR_2",
       "P06745_INYTENR_2", "Q8CIM3_VLLRPQTSEEVSQILR_3", "Q99LY9_KLGISLDR_2", "P24270_FSTVTGESGSADTVRDPR_3", "Q9CZD3_AEVSELPNVVR_2"]
println("null-grid: ", round(seconds_null, digits = 1), " s; alt-grid: ", round(seconds_alt, digits = 1), " s; ", length(strain_list), " strains")
println(rpad("peptide", 30), rpad("symbol", 9), rpad("peak marker", 18), "  null-grid  alt-grid  strain means   h2 null  h2 alt")
for name in ten
    j = findfirst(p -> startswith(p, name), peptide_name)
    j === nothing && (println(name, "  not found"); continue)
    i = argmax(strain_lod[:, j])
    println(rpad(peptide_name[j], 30), rpad(peptide_symbol[j], 9), rpad("Chr$(markers[i, 2]):$(round(parse(Float64, markers[i, 3]), digits = 1))", 18),
            lpad(round(null_scan.L[i, j], digits = 1), 9), lpad(round(alt_scan.L[i, j], digits = 1), 10), lpad(round(strain_lod[i, j], digits = 1), 14),
            lpad(null_scan.h2_null_list[j], 10), lpad(alt_scan.h2_panel[i, j], 8))
end

# ---- Step 4: all peptides, at each one's cis marker ----
with_cis = findall(>(0), cis_marker)
at_cis(L) = [L[cis_marker[j], j] for j in with_cis]
count_line(v) = join(["LOD >= $(c): $(count(>=(c), v))" for c in (4, 6, 10, 20)], "; ")
println("\npeptides by cis LOD (", length(with_cis), " peptides with a cis marker)")
println("  null-grid     ", count_line(at_cis(null_scan.L)))
println("  alt-grid      ", count_line(at_cis(alt_scan.L)))
println("  strain means  ", count_line(at_cis(strain_lod)))
strong = findall(>=(10.0), at_cis(alt_scan.L))
println("  among the ", length(strong), " peptides with alt-grid cis LOD >= 10: median null-grid ", round(median(at_cis(null_scan.L)[strong]), digits = 1),
        ", alt-grid ", round(median(at_cis(alt_scan.L)[strong]), digits = 1), ", strain means ", round(median(at_cis(strain_lod)[strong]), digits = 1))
println("peptides with any LOD >= 4 in the strain-mean scan: ", count(>=(4.0), vec(maximum(strain_lod, dims = 1))))
