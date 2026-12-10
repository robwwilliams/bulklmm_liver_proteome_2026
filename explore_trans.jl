# Williams et al. 2022 liver proteome: what a trans peak of LOD 4 means, and what the cis cofactor buys.
#
# Models, animals as the rows (as in run_liver_proteome.jl):
#
#     scan 2   y_j = mean + diet + age           + g_i b + polygenic + error
#     scan 3   y_j = mean + diet + age + cis_j   + g_i b + polygenic + error
#
# Three questions:
#   A. One peptide with a modest cis peak and a trans peak near LOD 4: how often does a scan of that one
#      peptide reach its trans LOD by chance?
#   B. Across all peptides: how many trans peaks does chance give, in scan 2 and in scan 3?
#   C. The strongest trans peaks: which proteins, where, and do the other peptides of the protein agree?
#
# Chance, with the strain as the unit: every strain is handed the scanned genotypes of another strain, the
# same for all its animals. The kinship matrix and, in scan 3, each peptide's real cis genotype stay with
# the animals, so the cis effect stays in the model and only the other markers are made null.
#
# Run from this folder:  julia --project=. -t 12 explore_trans.jl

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
kinship = calcKinship(read_matrix("geno_all.f64", n_animals, n_markers_all))

animals = readdlm(joinpath(prepared, "animals.csv"), ',', String; skipstart = 1)
strain = animals[:, 2]
diet_and_age = [parse.(Float64, animals[:, 3]) parse.(Float64, animals[:, 4]) ./ 365.25]

markers = readdlm(joinpath(prepared, "markers.csv"), ',', String; skipstart = 1)
marker_name, marker_chr, marker_mb = markers[:, 1], markers[:, 2], parse.(Float64, markers[:, 3])

peptides = readdlm(joinpath(prepared, "peptides.csv"), ',', String; skipstart = 1)
peptide_name, peptide_symbol, peptide_chr, peptide_mb = peptides[:, 1], peptides[:, 2], peptides[:, 3], peptides[:, 4]
cis_marker = parse.(Int, peptides[:, 5])
protein = [String(first(split(name, "_"))) for name in peptide_name] # UniProt accession, the start of the name

strain_list = unique(strain)
strain_index = [findfirst(==(s), strain_list) for s in strain]
representative = [findfirst(==(s), strain) for s in strain_list]
permuted_genotypes(rng) = genotypes[representative[randperm(rng, length(strain_list))[strain_index]], :]

function trans_peak(lod_matrix, peptide_rows)
    peak = fill(NaN, length(peptide_rows)); peak_marker = zeros(Int, length(peptide_rows))
    Threads.@threads for k in 1:length(peptide_rows)
        j = peptide_rows[k]
        peptide_chr[j] == "" && continue
        best, best_marker = -Inf, 0
        for i in 1:n_markers
            if marker_chr[i] != peptide_chr[j] && lod_matrix[i, k] > best
                best, best_marker = lod_matrix[i, k], i
            end
        end
        peak[k], peak_marker[k] = best, best_marker
    end
    return (lod = peak, marker = peak_marker)
end
count_at(values, cutoff) = count(v -> !isnan(v) && v >= cutoff, values)
counts(values) = [count_at(values, c) for c in lod_cutoffs]

scan2(levels, scanned) = bulkscan(levels, scanned, diet_and_age, kinship; method = "null-grid", h2_grid = h2_grid)
scan3(levels, scanned, cis) = bulkscan_cofactor(levels, scanned, diet_and_age, kinship, cis; cofactor_geno = genotypes, h2_grid = h2_grid)

note("Liver proteome, trans peaks and chance. Run on $(Dates.format(now(), "d u yyyy HH:MM")). BulkLMM from $(pkgdir(BulkLMM)).")
note("")

# ---- Step 2: the two scans of the real data ----
all_peptides = collect(1:n_peptides)
real2 = scan2(peptide_levels, genotypes)
real3 = scan3(peptide_levels, genotypes, cis_marker)
cis_lod2 = [cis_marker[j] > 0 ? real2.L[cis_marker[j], j] : NaN for j in all_peptides]
trans2 = trans_peak(real2.L, all_peptides)
trans3 = trans_peak(real3.L, all_peptides)

# ---- Step 3 (question A): one example peptide ----
# the peptide with a cis LOD between 2 and 4 whose trans peak in scan 2 is nearest 4.25
candidates = findall(j -> !isnan(cis_lod2[j]) && 2.0 <= cis_lod2[j] <= 4.0 && 4.0 <= trans2.lod[j] <= 4.5, all_peptides)
example = candidates[argmin(abs.(trans2.lod[candidates] .- 4.25))]
ex_marker = trans2.marker[example]
note("A. Example: peptide $(peptide_name[example]) of $(peptide_symbol[example]), gene on Chr $(peptide_chr[example]) at $(peptide_mb[example]) Mb.")
note("   $(length(candidates)) peptides have a cis LOD of 2 to 4 and a trans peak of 4 to 4.5; this is the one nearest 4.25.")
note("   scan 2: cis LOD $(round(cis_lod2[example], digits = 2)); trans peak LOD $(round(trans2.lod[example], digits = 2)) at $(marker_name[ex_marker]), Chr $(marker_chr[ex_marker]) $(marker_mb[ex_marker]) Mb; h2 $(real2.h2_null_list[example]).")
note("   scan 3: trans peak LOD $(round(trans3.lod[example], digits = 2)) at Chr $(marker_chr[trans3.marker[example]]) $(marker_mb[trans3.marker[example]]) Mb; LOD at the scan 2 peak marker $(round(real3.L[ex_marker, example], digits = 2)); h2 $(real3.h2_null_list[example]).")
same_protein = findall(==(protein[example]), protein)
note("   the protein has $(length(same_protein)) peptides; their LOD at that trans marker in scan 2: $(join(round.(real2.L[ex_marker, same_protein], digits = 1), ", "))")

n_single = 2000
rng = MersenneTwister(20261211)
null_trans_peak = Array{Float64}(undef, n_single)
example_levels = peptide_levels[:, example:example]
for r in 1:n_single
    out = scan2(example_levels, permuted_genotypes(rng))
    null_trans_peak[r] = trans_peak(out.L, [example]).lod[1]
end
threshold(p) = round(quantile(null_trans_peak, 1 - p), digits = 2)
p_of_peak = mean(null_trans_peak .>= trans2.lod[example])
note("   $(n_single) permutations of this one peptide, highest trans LOD in each:")
note("   genome-wide thresholds: P = 0.63 (suggestive) LOD $(threshold(0.63)); P = 0.10 LOD $(threshold(0.10)); P = 0.05 LOD $(threshold(0.05)); P = 0.01 LOD $(threshold(0.01))")
note("   genome-wide P of its trans peak: $(round(p_of_peak, digits = 3)); genome-wide P of LOD 4: $(round(mean(null_trans_peak .>= 4.0), digits = 3)), LOD 5: $(round(mean(null_trans_peak .>= 5.0), digits = 4)), LOD 6: $(round(mean(null_trans_peak .>= 6.0), digits = 4))")
note("   expected by chance among $(n_peptides) peptides at this peptide's rate: LOD >= 4: $(round(Int, mean(null_trans_peak .>= 4.0) * n_peptides)); LOD >= 5: $(round(Int, mean(null_trans_peak .>= 5.0) * n_peptides)); LOD >= 6: $(round(Int, mean(null_trans_peak .>= 6.0) * n_peptides))")

mkpath(results_folder)
writedlm(joinpath(results_folder, "example_peptide_profile.csv"),
         vcat(["marker" "chr" "Mb" "LOD_diet_age" "LOD_diet_age_cis"],
              hcat(marker_name, marker_chr, marker_mb, round.(real2.L[:, example], digits = 4), round.(real3.L[:, example], digits = 4))), ',')
writedlm(joinpath(results_folder, "example_peptide_info.csv"),
         ["peptide" "symbol" "gene_chr" "gene_Mb" "cis_marker" "suggestive" "significant"; peptide_name[example] peptide_symbol[example] peptide_chr[example] peptide_mb[example] marker_name[cis_marker[example]] threshold(0.63) threshold(0.05)], ',')
note("")

# ---- Step 4 (question B): chance across all peptides ----
n_permutations = 20
strong_cis = findall(v -> !isnan(v) && v >= 6.0, cis_lod2)
weak_cis = findall(v -> !isnan(v) && v < 6.0, cis_lod2)
chance = Dict(name => zeros(3) for name in ["scan 2, all", "scan 3, all", "scan 2, strong cis", "scan 3, strong cis"])
rng = MersenneTwister(20261212)
for r in 1:n_permutations
    scanned = permuted_genotypes(rng)
    peak2 = trans_peak(scan2(peptide_levels, scanned).L, all_peptides).lod
    peak3 = trans_peak(scan3(peptide_levels, scanned, cis_marker).L, all_peptides).lod
    chance["scan 2, all"] .+= counts(peak2) ./ n_permutations
    chance["scan 3, all"] .+= counts(peak3) ./ n_permutations
    chance["scan 2, strong cis"] .+= counts(peak2[strong_cis]) ./ n_permutations
    chance["scan 3, strong cis"] .+= counts(peak3[strong_cis]) ./ n_permutations
    GC.gc()
end
note("B. Peptides with a trans peak at LOD >= 4, 5, 6: observed, and the mean over $(n_permutations) permutations")
for (name, observed) in [("scan 2, all", counts(trans2.lod)), ("scan 3, all", counts(trans3.lod)),
                         ("scan 2, strong cis", counts(trans2.lod[strong_cis])), ("scan 3, strong cis", counts(trans3.lod[strong_cis]))]
    note("   $(rpad(name, 20)) observed $(join(observed, "; "))   chance $(join(round.(chance[name], digits = 1), "; "))")
end
note("   ($(length(strong_cis)) peptides have a cis LOD >= 6 in scan 2.)")
note("")

# ---- Step 5 (question C): the strongest trans peaks ----
strong_trans = sort(findall(v -> !isnan(v) && v >= 6.0, trans3.lod), by = j -> -trans3.lod[j])
rows = Any[]
for j in strong_trans
    m = trans3.marker[j]
    siblings = findall(==(protein[j]), protein)
    push!(rows, [peptide_name[j] peptide_symbol[j] peptide_chr[j] peptide_mb[j] round(cis_lod2[j], digits = 2) marker_name[m] marker_chr[m] marker_mb[m] round(trans3.lod[j], digits = 2) round(trans2.lod[j], digits = 2) length(siblings) count(>=(4.0), real3.L[m, siblings]) count(k -> !isnan(cis_lod2[k]) && cis_lod2[k] >= 4.0, siblings)])
end
header = ["peptide" "symbol" "gene_chr" "gene_Mb" "cis_LOD" "trans_marker" "trans_chr" "trans_Mb" "trans_LOD_with_cis_cofactor" "trans_LOD_without" "peptides_of_protein" "of_those_LOD4_at_trans_marker" "of_those_cis_LOD4"]
writedlm(joinpath(results_folder, "strong_trans_peaks.csv"), vcat(header, reduce(vcat, rows)), ',')
proteins_with_strong_trans = unique(protein[strong_trans])
note("C. $(length(strong_trans)) peptides have a trans peak of LOD >= 6 in scan 3, from $(length(proteins_with_strong_trans)) proteins.")
alone = count(j -> count(>=(4.0), real3.L[trans3.marker[j], findall(==(protein[j]), protein)]) == 1 && count(==(protein[j]), protein) >= 3, strong_trans)
note("   in $(alone) of them, the protein has 3 or more peptides and no other peptide reaches LOD 4 at that marker.")
write(joinpath(results_folder, "explore_trans_run_record.txt"), join(record, "\n") * "\n")
println("\nWrote results/example_peptide_profile.csv, strong_trans_peaks.csv, explore_trans_run_record.txt")
