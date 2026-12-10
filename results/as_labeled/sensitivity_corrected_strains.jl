# Sensitivity run: scan 2 (diet and age) again after giving 13 animals the genotypes of the strain their own
# liver proteome matches (results/strain_label_check.csv). Nothing else is changed, and the main results stay
# as they were; this only shows how much the 13 animals matter.
#
#     y_j = mean + diet + age + g_i b + polygenic + error      (null-grid, as in run_liver_proteome.jl)
#
# Run from this folder:  julia --project=. -t 12 sensitivity_corrected_strains.jl
using BulkLMM, LinearAlgebra, Statistics, DelimitedFiles
prepared = joinpath(@__DIR__, "data", "prepared")
read_matrix(file, rows, cols) = (A = Array{Float64}(undef, rows, cols); read!(joinpath(prepared, file), A); A)
peptide_levels = read_matrix("pheno.f64", 265, 32445)
genotypes = read_matrix("geno.f64", 265, 2691)
genotypes_all = read_matrix("geno_all.f64", 265, 21056)
animals = readdlm(joinpath(prepared, "animals.csv"), ',', String; skipstart = 1)
animal_id, strain = animals[:, 1], animals[:, 2]
diet_and_age = [parse.(Float64, animals[:, 3]) parse.(Float64, animals[:, 4]) ./ 365.25]
peptides = readdlm(joinpath(prepared, "peptides.csv"), ',', String; skipstart = 1)
peptide_chr = peptides[:, 3]; cis_marker = parse.(Int, peptides[:, 5])
marker_chr = readdlm(joinpath(prepared, "markers.csv"), ',', String; skipstart = 1)[:, 2]
h2_grid = collect(0.0:0.05:0.95)

# animal => the strain its proteome matches
proteome_strain = ["H1085" => "BXD34", "H2316" => "BXD34", "H0030" => "BXD75", "H0147" => "BXD75", "H0148" => "BXD75",
                   "H0328" => "BXD75", "H1398" => "BXD75", "H1866" => "BXD75", "H0777" => "BXD99",
                   "H1509" => "BXD24", "H1791" => "BXD70", "H1743" => "BXD44", "H1822" => "BXD102"]
changed = [first(p) for p in proteome_strain]
corrected, corrected_all, corrected_strain = copy(genotypes), copy(genotypes_all), copy(strain)
for (animal, new_strain) in proteome_strain
    row = findfirst(==(animal), animal_id)
    donor = findfirst(k -> strain[k] == new_strain && !(animal_id[k] in changed), 1:265) # an animal of that strain whose own label stands
    corrected[row, :] = genotypes[donor, :]; corrected_all[row, :] = genotypes_all[donor, :]; corrected_strain[row] = new_strain
end

function summary(label, scanned, scanned_all)
    out = bulkscan(peptide_levels, scanned, diet_and_age, calcKinship(scanned_all); method = "null-grid", h2_grid = h2_grid)
    cis = [cis_marker[j] > 0 ? out.L[cis_marker[j], j] : NaN for j in 1:32445]
    trans = fill(NaN, 32445)
    Threads.@threads for j in 1:32445
        peptide_chr[j] == "" && continue
        trans[j] = maximum(out.L[i, j] for i in 1:2691 if marker_chr[i] != peptide_chr[j])
    end
    count_at(v, c) = count(x -> !isnan(x) && x >= c, v)
    println(rpad(label, 34), " cis LOD >= 4, 6, 10: ", join([count_at(cis, c) for c in (4, 6, 10)], "; "),
            "   trans peak LOD >= 5, 6: ", join([count_at(trans, c) for c in (5, 6)], "; "),
            "   mean h2 ", round(mean(out.h2_null_list), digits = 3), "   sum of cis LOD over peptides with cis LOD >= 6 as labeled: ", round(Int, sum(cis[strong])))
    return cis
end
out0 = bulkscan(peptide_levels, genotypes, diet_and_age, calcKinship(genotypes_all); method = "null-grid", h2_grid = h2_grid)
strong = findall(j -> cis_marker[j] > 0 && out0.L[cis_marker[j], j] >= 6.0, 1:32445)
println("strains: ", length(unique(strain)), " as labeled, ", length(unique(corrected_strain)), " after the change; animals changed: ", length(changed))
cis_before = summary("genotypes as labeled", genotypes, genotypes_all)
cis_after = summary("13 animals given matching genotypes", corrected, corrected_all)
println("of the ", length(strong), " peptides with cis LOD >= 6 as labeled, the cis LOD rose in ", count(cis_after[strong] .> cis_before[strong]), "; median change ", round(median(cis_after[strong] .- cis_before[strong]), digits = 2))
