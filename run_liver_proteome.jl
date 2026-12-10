# Williams et al. 2022 liver proteome: BulkLMM scans with diet and age, with cis cofactors,
# and for marker-by-diet interaction.
#
# Model for peptide j and marker i, animals as the rows:
#
#     scan 1   y_j = mean                          + g_i b + polygenic + error    (as in the BulkLMM draft)
#     scan 2   y_j = mean + diet + age             + g_i b + polygenic + error
#     scan 3   y_j = mean + diet + age + cis_j     + g_i b + polygenic + error    (cis_j: marker nearest the gene)
#     scan 4   y_j = mean + diet + age + g_i       + (g_i x diet) c + polygenic + error    (test of c)
#     scan 5   d_j = mean                          + g_i b + polygenic + error    (strains as the rows)
#
# polygenic ~ N(0, sigma2_g K), error ~ N(0, sigma2_e I); K is 1 between animals of the same strain.
# h2 = sigma2_g/(sigma2_g + sigma2_e) is chosen for each peptide on a grid under its null model ("null-grid").
#
# Scan 5 is the check on scan 4 that keeps the strain as the unit: d_j is, for each strain kept on both diets,
# the mean of the peptide on high fat minus its mean on chow, after age is taken out. A marker that changes
# the effect of diet shows up as a marker effect on d_j.
#
# Run from this folder:  julia --project=. -t 12 run_liver_proteome.jl
# Inputs: data/prepared/ (written by prepare_liver_proteome.py). Outputs: results/.

using BulkLMM, LinearAlgebra, Statistics, Random, DelimitedFiles, Dates

const folder = @__DIR__
const prepared = joinpath(folder, "data", "prepared")
const results_folder = joinpath(folder, "results")
const h2_grid = collect(0.0:0.05:0.95)
const lod_cutoffs = [4.0, 5.0, 6.0]

record = String[]
note(text) = (println(text); push!(record, text))

# ---- Step 1: read the prepared data ----
dims = Dict(String(strip(k, ['"', ' ', '{'])) => parse(Int, strip(v, [' ', '}']))
            for (k, v) in split.(split(read(joinpath(prepared, "dims.json"), String), ","), ":"))
n_animals, n_peptides, n_markers, n_markers_all = dims["animals"], dims["peptides"], dims["markers"], dims["markers_all"]

read_matrix(file, rows, cols) = (A = Array{Float64}(undef, rows, cols); read!(joinpath(prepared, file), A); A)
peptide_levels = read_matrix("pheno.f64", n_animals, n_peptides)
genotypes = read_matrix("geno.f64", n_animals, n_markers)
genotypes_all = read_matrix("geno_all.f64", n_animals, n_markers_all)

animals = readdlm(joinpath(prepared, "animals.csv"), ',', String; skipstart = 1)
strain = animals[:, 2]
diet = parse.(Float64, animals[:, 3])            # 0 = chow, 1 = high fat
age_years = parse.(Float64, animals[:, 4]) ./ 365.25

markers = readdlm(joinpath(prepared, "markers.csv"), ',', String; skipstart = 1)
marker_name, marker_chr = markers[:, 1], markers[:, 2]

peptides = readdlm(joinpath(prepared, "peptides.csv"), ',', String; skipstart = 1)
peptide_name, peptide_symbol, peptide_chr = peptides[:, 1], peptides[:, 2], peptides[:, 3]
cis_marker = parse.(Int, peptides[:, 5])         # row of the marker nearest the gene; 0 = none

kinship = calcKinship(genotypes_all)
diet_and_age = [diet age_years]

note("Williams 2022 liver proteome, BulkLMM scans. Run on $(Dates.format(now(), "d u yyyy HH:MM")).")
note("Julia $(VERSION), $(Threads.nthreads()) Julia threads, $(BLAS.get_num_threads()) BLAS threads, BulkLMM $(pkgversion(BulkLMM)) from $(pkgdir(BulkLMM)).")
note("$(n_animals) animals in $(length(unique(strain))) BXD strains; $(n_peptides) peptides; $(n_markers) markers (one per run of identical neighbors, from $(n_markers_all)).")
note("h2 grid: $(first(h2_grid)) to $(last(h2_grid)) in steps of $(h2_grid[2]-h2_grid[1]). Method: null-grid.")
note("")

# ---- Step 2: helpers for the summaries ----
# genomic inflation: median chi-square of the LOD scores over the median of chi-square(1)
function inflation(lod_matrix; sample_size = 5_000_000, seed = 1)
    rng = MersenneTwister(seed)
    picked = lod_matrix[rand(rng, 1:length(lod_matrix), sample_size)]
    return median(picked) * 2 * log(10) / 0.4549364
end

# the LOD score at each peptide's own cis marker
cis_lod(lod_matrix) = [cis_marker[j] > 0 ? lod_matrix[cis_marker[j], j] : NaN for j in 1:n_peptides]

# the highest LOD score on chromosomes other than the gene's own (trans), and where it is
function trans_peak(lod_matrix)
    peak = fill(NaN, n_peptides); peak_marker = zeros(Int, n_peptides)
    Threads.@threads for j in 1:n_peptides
        peptide_chr[j] == "" && continue
        best, best_marker = -Inf, 0
        for i in 1:n_markers
            if marker_chr[i] != peptide_chr[j] && lod_matrix[i, j] > best
                best, best_marker = lod_matrix[i, j], i
            end
        end
        peak[j], peak_marker[j] = best, best_marker
    end
    return (lod = peak, marker = peak_marker)
end

count_at(values, cutoff) = count(v -> !isnan(v) && v >= cutoff, values)
counts_line(values) = join(["LOD >= $(Int(c)): $(count_at(values, c))" for c in lod_cutoffs], "; ")

function timed(scan_function)
    start = time(); out = scan_function(); return (out, round(time() - start, digits = 1))
end

# compile everything on a small piece first, so that the timings below are of the scans alone
let few = 1:40
    bulkscan(peptide_levels[:, few], genotypes, kinship; method = "null-grid", h2_grid = h2_grid)
    bulkscan(peptide_levels[:, few], genotypes, diet_and_age, kinship; method = "null-grid", h2_grid = h2_grid)
    bulkscan_cofactor(peptide_levels[:, few], genotypes, diet_and_age, kinship, cis_marker[few]; h2_grid = h2_grid)
    bulkscan_interaction(peptide_levels[:, few], genotypes, reshape(age_years, :, 1), kinship, diet; h2_grid = h2_grid)
end

# ---- Step 3: scan 1, no covariates ----
(scan1, seconds1) = timed(() -> bulkscan(peptide_levels, genotypes, kinship; method = "null-grid", h2_grid = h2_grid))
h2_scan1 = scan1.h2_null_list
cis_scan1 = cis_lod(scan1.L)
trans_scan1 = trans_peak(scan1.L)
note("Scan 1, no covariates: $(seconds1) s. Mean h2 $(round(mean(h2_scan1), digits = 3)). Inflation $(round(inflation(scan1.L), digits = 2)).")
note("  peptides with a cis LOD:    $(counts_line(cis_scan1))")
note("  peptides with a trans peak: $(counts_line(trans_scan1.lod))")
scan1 = nothing; GC.gc()

# ---- Step 4: scan 2, diet and age ----
(scan2, seconds2) = timed(() -> bulkscan(peptide_levels, genotypes, diet_and_age, kinship; method = "null-grid", h2_grid = h2_grid))
h2_scan2 = scan2.h2_null_list
cis_scan2 = cis_lod(scan2.L)
cis_effect_scan2 = [cis_marker[j] > 0 ? scan2.B[cis_marker[j], j] : NaN for j in 1:n_peptides]
trans_scan2 = trans_peak(scan2.L)
note("Scan 2, diet and age: $(seconds2) s. Mean h2 $(round(mean(h2_scan2), digits = 3)). Inflation $(round(inflation(scan2.L), digits = 2)).")
note("  peptides with a cis LOD:    $(counts_line(cis_scan2))")
note("  peptides with a trans peak: $(counts_line(trans_scan2.lod))")
scan2 = nothing; GC.gc()

# ---- Step 5: scan 3, diet, age and each peptide's cis marker ----
(scan3, seconds3) = timed(() -> bulkscan_cofactor(peptide_levels, genotypes, diet_and_age, kinship, cis_marker; h2_grid = h2_grid))
h2_scan3 = scan3.h2_null_list
trans_scan3 = trans_peak(scan3.L)
note("Scan 3, diet, age and cis cofactor: $(seconds3) s. Mean h2 $(round(mean(h2_scan3), digits = 3)). Inflation $(round(inflation(scan3.L), digits = 2)).")
note("  peptides with a trans peak: $(counts_line(trans_scan3.lod))")
strong_cis = findall(v -> !isnan(v) && v >= 6.0, cis_scan2)
note("  among the $(length(strong_cis)) peptides with cis LOD >= 6 in scan 2:")
note("    mean h2: scan 2 $(round(mean(h2_scan2[strong_cis]), digits = 3)), scan 3 $(round(mean(h2_scan3[strong_cis]), digits = 3))")
note("    trans peak, scan 2: $(counts_line(trans_scan2.lod[strong_cis]))")
note("    trans peak, scan 3: $(counts_line(trans_scan3.lod[strong_cis]))")
note("    median trans peak LOD: scan 2 $(round(median(trans_scan2.lod[strong_cis]), digits = 2)), scan 3 $(round(median(trans_scan3.lod[strong_cis]), digits = 2))")
scan3 = nothing; GC.gc()

# ---- Step 6: scan 4, marker-by-diet interaction, animals as the rows ----
(scan4, seconds4) = timed(() -> bulkscan_interaction(peptide_levels, genotypes, reshape(age_years, :, 1), kinship, diet; h2_grid = h2_grid))
interaction_peak = vec(maximum(scan4.L_int, dims = 1))
interaction_marker = [argmax(view(scan4.L_int, :, j)) for j in 1:n_peptides]
interaction_effect = [scan4.B_int[interaction_marker[j], j] for j in 1:n_peptides]
note("Scan 4, marker-by-diet interaction (animals): $(seconds4) s. Inflation $(round(inflation(scan4.L_int), digits = 2)).")
note("  peptides with an interaction peak: $(counts_line(interaction_peak))")

# ---- Step 7: scan 5, the same question with strains as the rows ----
# take age out of each peptide (slope from a fit with diet and age), then average within strain and diet
design = [ones(n_animals) diet age_years]
age_slope = (design \ peptide_levels)[3, :]
age_adjusted = peptide_levels .- (age_years .- mean(age_years)) * age_slope'

strains_both = [s for s in unique(strain) if any(diet[strain .== s] .== 0) && any(diet[strain .== s] .== 1)]
n_strains = length(strains_both)
diet_difference = Array{Float64}(undef, n_strains, n_peptides)
difference_weights = Array{Float64}(undef, n_strains)
first_animal = Array{Int}(undef, n_strains)
for (k, s) in enumerate(strains_both)
    on_chow = findall((strain .== s) .& (diet .== 0)); on_high_fat = findall((strain .== s) .& (diet .== 1))
    diet_difference[k, :] = vec(mean(age_adjusted[on_high_fat, :], dims = 1) .- mean(age_adjusted[on_chow, :], dims = 1))
    difference_weights[k] = 1 / sqrt(1/length(on_chow) + 1/length(on_high_fat)) # the difference of two means
    first_animal[k] = first(on_chow)
end
strain_genotypes = genotypes[first_animal, :]
strain_kinship = calcKinship(genotypes_all[first_animal, :])

bulkscan(diet_difference[:, 1:40], strain_genotypes, strain_kinship; method = "null-grid", h2_grid = h2_grid, weights = difference_weights)
(scan5, seconds5) = timed(() -> bulkscan(diet_difference, strain_genotypes, strain_kinship; method = "null-grid", h2_grid = h2_grid, weights = difference_weights))
strain_peak = vec(maximum(scan5.L, dims = 1))
strain_at_animal_peak = [scan5.L[interaction_marker[j], j] for j in 1:n_peptides]
note("Scan 5, diet difference by strain ($(n_strains) strains on both diets): $(seconds5) s. Inflation $(round(inflation(scan5.L), digits = 2)).")
note("  peptides with a peak: $(counts_line(strain_peak))")
strong_interaction = findall(>=(6.0), interaction_peak)
note("  of the $(length(strong_interaction)) peptides with an animal-level interaction peak of LOD >= 6, the strain-level LOD at the same marker is")
note("    >= 3 for $(count(>=(3.0), strain_at_animal_peak[strong_interaction])), >= 4 for $(count(>=(4.0), strain_at_animal_peak[strong_interaction])); median $(round(median(strain_at_animal_peak[strong_interaction]), digits = 2))")
rng = MersenneTwister(2)
picked = rand(rng, 1:length(scan5.L), 2_000_000)
note("  correlation of animal-level and strain-level LOD scores over 2 million marker-peptide pairs: $(round(cor(scan4.L_int[picked], scan5.L[picked]), digits = 3))")

# ---- Step 8: what chance gives, with the strain as the unit ----
# Each permutation hands every strain the genotypes of another strain, the same for all its animals. The
# links between genotype and peptide are broken, while replicates of a strain stay together. The counts
# below are the mean number of peptides per permutation that pass each cutoff.
n_permutations = 5
strain_list = unique(strain)
strain_index = [findfirst(==(s), strain_list) for s in strain]
representative = [findfirst(==(s), strain) for s in strain_list] # one animal of each strain
chance = Dict(name => zeros(length(lod_cutoffs)) for name in ["cis, diet and age", "trans, diet and age", "trans, diet, age and cis", "interaction, animals", "diet difference, strains"])
add_counts!(name, values) = (chance[name] .+= [count_at(values, c) for c in lod_cutoffs] ./ n_permutations)
rng = MersenneTwister(20261210)
for r in 1:n_permutations
    shuffled = randperm(rng, length(strain_list))
    donor = representative[shuffled[strain_index]]             # for each animal, the animal whose genotypes it gets
    genotypes_p = genotypes[donor, :]
    kinship_p = calcKinship(genotypes_all[donor, :])
    out = bulkscan(peptide_levels, genotypes_p, diet_and_age, kinship_p; method = "null-grid", h2_grid = h2_grid)
    add_counts!("cis, diet and age", cis_lod(out.L)); add_counts!("trans, diet and age", trans_peak(out.L).lod)
    out = bulkscan_cofactor(peptide_levels, genotypes_p, diet_and_age, kinship_p, cis_marker; h2_grid = h2_grid)
    add_counts!("trans, diet, age and cis", trans_peak(out.L).lod)
    out = bulkscan_interaction(peptide_levels, genotypes_p, reshape(age_years, :, 1), kinship_p, diet; h2_grid = h2_grid)
    add_counts!("interaction, animals", vec(maximum(out.L_int, dims = 1)))
    out = bulkscan(diet_difference, genotypes_p[first_animal, :], calcKinship(genotypes_all[donor[first_animal], :]);
                   method = "null-grid", h2_grid = h2_grid, weights = difference_weights)
    add_counts!("diet difference, strains", vec(maximum(out.L, dims = 1)))
    out = nothing; GC.gc()
end
note("")
note("Chance: mean number of peptides per permutation of strain genotypes ($(n_permutations) permutations) at LOD >= $(join(Int.(lod_cutoffs), ", "))")
for name in ["cis, diet and age", "trans, diet and age", "trans, diet, age and cis", "interaction, animals", "diet difference, strains"]
    note("  $(rpad(name, 26)) $(join(round.(chance[name], digits = 1), "; "))")
end

# ---- Step 9: write the table of peptides and the run record ----
mkpath(results_folder)
marker_or_blank(i) = i > 0 ? marker_name[i] : ""
header = ["peptide" "symbol" "gene_chr" "cis_marker" "h2_no_covariates" "h2_diet_age" "h2_diet_age_cis" "cis_LOD_no_covariates" "cis_LOD_diet_age" "cis_effect_diet_age" "trans_peak_LOD_diet_age" "trans_peak_marker_diet_age" "trans_peak_LOD_diet_age_cis" "trans_peak_marker_diet_age_cis" "interaction_peak_LOD" "interaction_peak_marker" "interaction_effect" "strain_level_LOD_at_interaction_peak"]
round3(v) = isnan(v) ? "" : string(round(v, digits = 3))
table = hcat(peptide_name, peptide_symbol, peptide_chr, marker_or_blank.(cis_marker),
             round3.(h2_scan1), round3.(h2_scan2), round3.(h2_scan3),
             round3.(cis_scan1), round3.(cis_scan2), round3.(cis_effect_scan2),
             round3.(trans_scan2.lod), marker_or_blank.(trans_scan2.marker),
             round3.(trans_scan3.lod), marker_or_blank.(trans_scan3.marker),
             round3.(interaction_peak), marker_name[interaction_marker], round3.(interaction_effect),
             round3.(strain_at_animal_peak))
writedlm(joinpath(results_folder, "liver_proteome_peptides.csv"), vcat(header, table), ',')
write(joinpath(results_folder, "liver_proteome_run_record.txt"), join(record, "\n") * "\n")
println("\nWrote results/liver_proteome_peptides.csv and results/liver_proteome_run_record.txt")
