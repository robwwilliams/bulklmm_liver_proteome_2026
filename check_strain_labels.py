"""Which strain does each animal's liver proteome say it is?

Rob's suggestion (10 December 2026): reassign animals "based on the highest cis eQTLs". Here, cis pQTLs.

For each animal:
  1. Take the peptides with the strongest cis effects: a LOD of 10 or more in a plain regression of the
     peptide (diet and age taken out) on the genotype at its cis marker, animals as the rows. Keep the
     best peptide of each protein, so that each protein counts once. (The null-grid cis LOD used at first
     understates strong cis effects about threefold and gave too few proteins to separate substrains.)
  2. For each such peptide, compare the animal's level (diet and age taken out) with the mean of the
     animals that carry B and the mean of those that carry D at the peptide's cis marker. The animals
     that share the animal's own labeled strain are left out of those means, so a wrong label cannot
     support itself. The comparison gives a log-likelihood ratio for D against B.
  3. Score every strain in the BXD-Longevity genotype file by adding the ratios with the sign its own
     genotype gives. The strain with the highest score is the best match.

Inputs: data/prepared/, results/liver_proteome_peptides.csv, data/BXD-Longevity.geno,
        data/case_attributes_BXD-Longevity.json, data/pride/file_listing.html
Output: results/strain_label_check.csv, and a summary on screen.
"""

import csv
import json
import os
import re

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
PREPARED = os.path.join(DATA, "prepared")
RESULTS = os.path.join(HERE, "results")
MIN_CIS_LOD = 10.0

# ---- Step 1: animals, peptide levels with diet and age taken out ----
animals = list(csv.DictReader(open(os.path.join(PREPARED, "animals.csv"))))
animal_ids = [a["id"] for a in animals]
label = np.array([a["strain"] for a in animals])
n_animals = len(animals)
peptide_table = list(csv.DictReader(open(os.path.join(RESULTS, "liver_proteome_peptides.csv"))))
n_peptides = len(peptide_table)
levels = np.fromfile(os.path.join(PREPARED, "pheno.f64"), dtype="<f8").reshape(n_peptides, n_animals).T

design = np.column_stack([np.ones(n_animals), [float(a["diet_HF"]) for a in animals], [float(a["age_days"]) for a in animals]])

# ---- Step 2: the best strong-cis peptide of each protein ----
n_markers = sum(1 for _ in open(os.path.join(PREPARED, "markers.csv"))) - 1
marker_names = [r["marker"] for r in csv.DictReader(open(os.path.join(PREPARED, "markers.csv")))]
prepared_genotypes = np.fromfile(os.path.join(PREPARED, "geno.f64"), dtype="<f8").reshape(n_markers, n_animals).T
cis_row = np.array([int(r["cis_marker_row"]) for r in csv.DictReader(open(os.path.join(PREPARED, "peptides.csv")))])

adjusted = levels - design @ np.linalg.lstsq(design, levels, rcond=None)[0]
has_cis = np.where(cis_row > 0)[0]
g = prepared_genotypes[:, cis_row[has_cis] - 1]
g = g - g.mean(axis=0)
y = adjusted[:, has_cis] - adjusted[:, has_cis].mean(axis=0)
r_squared = (g * y).sum(axis=0) ** 2 / ((g**2).sum(axis=0) * (y**2).sum(axis=0))
simple_cis_lod = np.zeros(n_peptides)
simple_cis_lod[has_cis] = -(n_animals / 2) * np.log10(1 - r_squared)

best_of_protein = {}
for k in np.where(simple_cis_lod >= MIN_CIS_LOD)[0]:
    protein = peptide_table[k]["peptide"].split("_")[0]
    if protein not in best_of_protein or simple_cis_lod[k] > simple_cis_lod[best_of_protein[protein]]:
        best_of_protein[protein] = k
chosen = sorted(best_of_protein.values())
cis_marker_of = [marker_names[cis_row[k] - 1] for k in chosen]
chosen_levels = adjusted[:, chosen]
print(f"peptides used: {len(chosen)} (one per protein, simple cis LOD >= {MIN_CIS_LOD:g})")

# ---- Step 3: genotypes of every strain in the study at those cis markers ----
attributes = {e["strain"]: e["case_attributes"] for e in json.load(open(os.path.join(DATA, "case_attributes_BXD-Longevity.json")))["data"]["values"]}
code = {"B": 0.0, "D": 1.0, "H": 0.5, "U": np.nan}
wanted = set(cis_marker_of)
genotype_rows = {}
with open(os.path.join(DATA, "BXD-Longevity.geno")) as handle:
    for line in handle:
        if line.startswith(("@", "#")):
            continue
        fields = line.rstrip("\n").split("\t")
        if fields[0] == "Chr":
            columns = fields[4:]
            continue
        if fields[1] in wanted:
            genotype_rows[fields[1]] = np.array([code[v] for v in fields[4:]])

strain_of_column = [attributes.get(c, {}).get("Strain", "") for c in columns]
strains = sorted({s for s in strain_of_column if s.startswith("BXD")})
first_column = {s: strain_of_column.index(s) for s in strains}
strain_genotypes = np.array([[genotype_rows[m][first_column[s]] for m in cis_marker_of] for s in strains])  # strains x peptides
own_genotypes = np.array([[genotype_rows[m][columns.index(i)] for m in cis_marker_of] for i in animal_ids])  # animals x peptides
print(f"strains scored: {len(strains)}")

# ---- Step 4: log-likelihood ratio of D against B for every animal and peptide ----
ratio = np.zeros_like(chosen_levels)
for s in set(label):
    inside = label == s
    outside = ~inside
    for k in range(len(chosen)):
        g = own_genotypes[outside, k]
        y = chosen_levels[outside, k]
        mean_b, mean_d = y[g == 0].mean(), y[g == 1].mean()
        pooled_sd = np.sqrt((((y[g == 0] - mean_b) ** 2).sum() + ((y[g == 1] - mean_d) ** 2).sum()) / ((g == 0).sum() + (g == 1).sum() - 2))
        yi = chosen_levels[inside, k]
        ratio[inside, k] = ((yi - mean_b) ** 2 - (yi - mean_d) ** 2) / (2 * pooled_sd**2)

sign = np.where(np.isnan(strain_genotypes), 0.0, 2 * strain_genotypes - 1)  # +1 for D, -1 for B, 0 if unknown or heterozygous
score = ratio @ sign.T  # animals x strains

# Rob (10 December 2026): "You only need about 10 cis eQTL to assign them correctly."
# The same score from the ten proteins with the highest cis LOD only.
cis_lod_of_chosen = simple_cis_lod[chosen]
top_ten = np.argsort(-cis_lod_of_chosen)[:10]
score_top_ten = ratio[:, top_ten] @ sign[:, top_ten].T

# ---- Step 5: report ----
pride_label = {}
listing = open(os.path.join(DATA, "pride", "file_listing.html")).read()
for name in set(re.findall(r'<a href="([^"]+\.wiff)">', listing)):
    m = re.search(r"_([A-Za-z0-9]+)_(?:CD|HF)_(?:ET)?0*(\d+)_", name)
    if m:
        pride_label["H%04d" % int(m.group(2))] = m.group(1) if m.group(1).startswith("BXD") else "BXD" + m.group(1)

rows, disagree, margins = [], [], {}
for a in range(n_animals):
    order = np.argsort(-score[a])
    best, second = strains[order[0]], strains[order[1]]
    labeled_rank = int(np.where(np.array(strains)[order] == label[a])[0][0]) + 1
    # share of the chosen peptides at which the best strain and the labeled strain have different genotypes
    differ = int((strain_genotypes[order[0]] != strain_genotypes[strains.index(label[a])]).sum())
    rows.append([animal_ids[a], label[a], pride_label.get(animal_ids[a], ""), best, round(score[a, order[0]], 1), second,
                 round(score[a, order[1]], 1), round(score[a, strains.index(label[a])], 1), labeled_rank, differ,
                 # with ten proteins many strains tie, so ask whether the full-set best match is among the top-ten winners
                 "yes" if score_top_ten[a, order[0]] >= score_top_ten[a].max() - 1e-9 else "no",
                 "yes" if score_top_ten[a, strains.index(label[a])] >= score_top_ten[a].max() - 1e-9 else "no"])
    if best != label[a]:
        disagree.append(rows[-1])
        margins[animal_ids[a]] = (round(score[a, order[0]] - score[a, strains.index(label[a])], 1), differ)

with open(os.path.join(RESULTS, "strain_label_check.csv"), "w", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["animal", "labeled_strain", "PRIDE_strain", "best_match", "best_score", "second_match", "second_score",
                     "score_of_labeled_strain", "rank_of_labeled_strain", "peptides_where_best_and_labeled_differ",
                     "best_match_wins_with_top_ten", "labeled_strain_wins_with_top_ten"])
    writer.writerows(rows)

print(f"animals whose best match is their labeled strain: {n_animals - len(disagree)} of {n_animals}")
real = [r for r in disagree if r[9] > 0]  # the best match and the labeled strain differ at some of the peptides
print(f"of the others, {len(disagree) - len(real)} are ties between strains with identical genotypes at these markers; {len(real)} are real mismatches")
print(f"with the ten strongest proteins only: the best match wins for {sum(r[10] == 'yes' for r in real)} of the {len(real)} mismatches, "
      f"and the labeled strain wins for {sum(r[11] == 'yes' for r in real)} of them; "
      f"the labeled strain wins for {sum(r[11] == 'yes' for r in rows if r not in real)} of the other {n_animals - len(real)} animals")
print("animals whose best match is another strain:")
print("  animal  labeled  PRIDE  best (score)  second (score)  labeled score  rank  peptides that differ  top ten: best wins, labeled wins")
for r in disagree:
    print("  ", *r)
print("the nine animals whose PRIDE and GeneNetwork strains differ:")
for r in rows:
    if r[0] in ("H1068", "H1071", "H1080", "H1899", "H1707", "H1710", "H1713", "H1790", "H1793"):
        pride = r[2]
        pride_score = round(score[animal_ids.index(r[0]), strains.index(pride)], 1) if pride in strains else "strain not in genotype file"
        print("  ", r[0], "GeneNetwork", r[1], "score", r[7], "| PRIDE", pride, "score", pride_score, "| best", r[3], r[4])

# ---- Step 6: markers where every animal of a strain contradicts the strain's genotype ----
# If all the animals of a strain say B where the genotype file says D (or the reverse), the genotype of that
# strain at that marker is the likelier error, not the animals. Only confident calls count (|ratio| > 2),
# and at least two animals must make one.
marker_place = {r["marker"]: (r["chr"], r["Mb"]) for r in csv.DictReader(open(os.path.join(PREPARED, "markers.csv")))}
discrepancies = []
for s in sorted(set(label)):
    members = np.where(label == s)[0]
    genotype = strain_genotypes[strains.index(s)]
    for k in range(len(chosen)):
        confident = members[np.abs(ratio[members, k]) > 2]
        if len(confident) >= 2 and genotype[k] in (0.0, 1.0) and np.all((ratio[confident, k] > 0) != (genotype[k] == 1.0)):
            chromosome, mb = marker_place[cis_marker_of[k]]
            discrepancies.append([s, peptide_table[chosen[k]]["symbol"], cis_marker_of[k], chromosome, mb,
                                  "D" if genotype[k] == 1.0 else "B", "B" if genotype[k] == 1.0 else "D", len(confident), len(members)])
with open(os.path.join(RESULTS, "strain_genotype_discrepancies.csv"), "w", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["strain", "protein", "cis_marker", "chr", "Mb", "genotype_in_file", "animals_say", "animals_with_confident_call", "animals_of_strain"])
    writer.writerows(discrepancies)
print(f"markers where every confident animal of a strain contradicts the strain's genotype: {len(discrepancies)} "
      f"(strain, protein, place, file says, animals say, animals): ")
for d in discrepancies:
    print(f"   {d[0]:8s} {d[1]:10s} Chr{d[3]}:{float(d[4]):.1f}  file {d[5]}, animals {d[6]}  ({d[7]} of {d[8]})")

print("margin of the best match over the labeled strain (log-likelihood units), and the proteins at which the two strains differ:")
for animal, (margin, differ) in sorted(margins.items(), key=lambda kv: -kv[1][0]):
    r = next(x for x in rows if x[0] == animal)
    print(f"   {animal}  labeled {r[1]:7s} best {r[3]:7s} margin {margin:7.1f}  proteins that differ {differ}")
