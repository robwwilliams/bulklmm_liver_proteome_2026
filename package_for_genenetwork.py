"""Package the corrected liver proteome of Williams et al. 2022 for GeneNetwork.

Rob, 10 December 2026: "package up a corrected data matrix for GeneNetwork labeled with today's date and then
send to Evan and Arthur and Saunak."

Four GeneNetwork datasets hold these data:
  GN886  EPFL-ETHZ-BXD-LivProtCD-HF-1119      individual animals (group BXD-Longevity)
  GN887  EPFL-ETHZ-BXD-LivProtAvg-CD-HF-1119  strain means, both diets (group BXD)
  GN888  EPFL-ETHZ-BXD-LivProtAvg-CD-1119     strain means, chow
  GN889  EPFL-ETHZ-BXD-LivProtAvg-HFD-1119    strain means, high fat

What is corrected (data/sample_corrections.csv, from check_strain_labels.py and check_diet_labels.py):
  - Two pairs of samples were exchanged. Their data columns are exchanged back, so each animal ID carries its
    own proteome and its own record (strain, diet, age, sex) stands.
  - Fourteen animals take another strain, the one in GeneNetwork's genotype file that their cis pQTLs match.
  - Two DBA/2J animals go from chow to high fat (PRIDE run names and their proteomes agree).
  - The three strain-mean matrices are computed again from the corrected individual data.

Steps:
  1. Read the individual data and GeneNetwork's records.
  2. Check the method: strain means from the UNCORRECTED records should reproduce GN887, GN888 and GN889.
  3. Apply the corrections.
  4. Write the corrected matrices, the tables of changes, a summary of what moved, and the README.

Run from this folder:  ../bxd_mortality_rates_2026/.venv/bin/python package_for_genenetwork.py
"""

import csv
import json
import os
import shutil

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
DATE = "10Dec2026"
NAME = f"ETHZ_BXD_Liver_Proteome_Corrected_{DATE}_v1"  # the proteomics was done at ETHZ only (Rob, 10 December 2026)
OUT = os.path.join(HERE, "packages", NAME)
os.makedirs(OUT, exist_ok=True)

DIET_CHANGES = {"H1140": "HF", "H1141": "HF"}  # DBA/2J; GeneNetwork says CD
DIET_BASIS = "PRIDE run name says HF; proteome diet score {score} (chow median -0.97, high fat median +0.92)"

# ---- Step 1: individual data and records ----
attributes = {e["strain"]: e["case_attributes"] for e in json.load(open(os.path.join(DATA, "case_attributes_BXD-Longevity.json")))["data"]["values"]}
values_of = {}
with open(os.path.join(DATA, "EPFL-ETHZ-BXD-LivProtCD-HF-1119.csv")) as handle:
    reader = csv.reader(handle)
    peptides = next(reader)[1:]
    for row in reader:
        if row[1] != "x":
            values_of[row[0]] = row[1:]
animals = sorted(values_of)
levels = np.array([[float(v) for v in values_of[a]] for a in animals])
print(f"individual data: {len(animals)} animals, {len(peptides)} peptides")


def strain_means(matrix, strain, keep):
    """Mean of each peptide over the kept animals of each strain; also the number of animals."""
    means, counts = {}, {}
    for s in sorted(set(strain[keep])):
        rows = keep & (strain == s)
        means[s] = matrix[rows].mean(axis=0)
        counts[s] = int(rows.sum())
    return means, counts


gn_text = {}  # (dataset, strain) -> the values exactly as GeneNetwork serves them


def read_gn_means(dataset):
    table = {}
    with open(os.path.join(DATA, "gn_strain_means", dataset + ".csv")) as handle:
        reader = csv.reader(handle)
        next(reader)
        for row in reader:
            if row[1] != "x":
                table[row[0]] = np.array([float(v) if v != "x" else np.nan for v in row[1:]])
                gn_text[(dataset, row[0])] = row[1:]
    return table


# ---- Step 2: do uncorrected records reproduce GeneNetwork's strain means? ----
gn_strain = np.array([attributes[a]["Strain"] for a in animals])
gn_diet = np.array([attributes[a]["Tx"] for a in animals])
everyone = np.ones(len(animals), dtype=bool)
datasets = [("GN887", "EPFL-ETHZ-BXD-LivProtAvg-CD-HF-1119", "CD+HFD", None),
            ("GN888", "EPFL-ETHZ-BXD-LivProtAvg-CD-1119", "CD", "CD"),
            ("GN889", "EPFL-ETHZ-BXD-LivProtAvg-HFD-1119", "HFD", "HF")]
gn_tables, reproduction = {}, []
for accession, dataset, label, diet in datasets:
    gn_tables[accession] = read_gn_means(dataset)
    keep = everyone if diet is None else gn_diet == diet
    means, counts = strain_means(levels, gn_strain, keep)
    shared = sorted(set(means) & set(gn_tables[accession]))
    difference = np.array([np.abs(means[s] - gn_tables[accession][s]) for s in shared])
    exact_strains = [s for s, d in zip(shared, difference) if np.nanmax(d) <= 0.00051]
    line = (f"{accession} ({label}): GeneNetwork has {len(gn_tables[accession])} strains, the individual data give {len(means)}; "
            f"{len(exact_strains)} of {len(shared)} shared strains are reproduced to the third decimal; "
            f"median |difference| over all values {np.nanmedian(difference):.4f}")
    reproduction.append(line)
    print(line)
    off = [(s, round(float(np.nanmedian(d)), 3)) for s, d in zip(shared, difference) if np.nanmax(d) > 0.00051]
    if off:
        print("   strains not reproduced (median |difference|):", off[:20])
    only = sorted(set(means) ^ set(gn_tables[accession]))
    if only:
        print("   strains in one source only:", only)

# ---- Step 3: apply the corrections ----
corrections = {r["animal"]: r for r in csv.DictReader(open(os.path.join(DATA, "sample_corrections.csv")))}
partner = {a: r["basis"].split("exchanged with ")[1][:5] for a, r in corrections.items() if "exchanged with" in r["basis"]}
diet_score = {r["animal"]: r["proteome_score"] for r in csv.DictReader(open(os.path.join(HERE, "results", "diet_label_check.csv")))}
row_of = {a: k for k, a in enumerate(animals)}

# exchanged samples: each animal ID takes the data column that was filed under its partner
source_column = {a: partner.get(a, a) for a in animals}
corrected_levels = levels[[row_of[source_column[a]] for a in animals]]
corrected_values = {a: values_of[source_column[a]] for a in animals}

strain = gn_strain.copy()
diet = gn_diet.copy()
attribute_changes = []
for a in animals:
    if a in corrections and a not in partner:
        new_strain = corrections[a]["corrected_strain"]
        attribute_changes.append([a, "Strain", gn_strain[row_of[a]], new_strain, corrections[a]["basis"]])
        strain[row_of[a]] = new_strain
    if a in DIET_CHANGES:
        attribute_changes.append([a, "Tx", gn_diet[row_of[a]], DIET_CHANGES[a], DIET_BASIS.format(score=diet_score[a])])
        diet[row_of[a]] = DIET_CHANGES[a]

# ---- Step 4: write ----
def write_matrix(file_name, columns, column_values):
    with open(os.path.join(OUT, file_name), "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["ProbeSet"] + columns)
        for k, peptide in enumerate(peptides):
            writer.writerow([peptide] + [column_values[c][k] for c in columns])


individual_file = f"GN886_LivProt_Individual_CD-HFD_corrected_{DATE}.tsv"
write_matrix(individual_file, animals, corrected_values)

gn_order = list(gn_tables["GN887"])  # the order in which GeneNetwork lists the strains
count_table, moved, mean_files = {}, [], []
for accession, dataset, label, diet_code in datasets:
    keep = everyone if diet_code is None else diet == diet_code
    keep_before = everyone if diet_code is None else gn_diet == diet_code
    means, counts = strain_means(corrected_levels, strain, keep)
    order = [s for s in gn_order if s in means] + sorted(set(means) - set(gn_order))
    old = gn_tables[accession]
    columns = {}
    for s in order:
        # the data columns that feed this strain mean, before and after the corrections
        before = {a for a in animals if keep_before[row_of[a]] and gn_strain[row_of[a]] == s}
        after = {source_column[a] for a in animals if keep[row_of[a]] and strain[row_of[a]] == s}
        if before == after and s in old:
            columns[s] = gn_text[(dataset, s)]  # nothing changed: GeneNetwork's own values, untouched
        else:
            columns[s] = [f"{v:.3f}" for v in means[s]]
            if s not in old:
                moved.append([accession, label, s, "new strain in this dataset", counts[s], ""])
            else:
                change = np.abs(means[s] - old[s])
                if np.nanmax(change) > 0.00051:
                    moved.append([accession, label, s, "changed", counts[s], f"{np.nanmedian(change):.3f}"])
                else:
                    moved.append([accession, label, s, "records changed, but the corrected mean equals the one GeneNetwork already has", counts[s], "0.000"])
    for s in sorted(set(old) - set(means)):
        moved.append([accession, label, s, "removed: no animal of this strain remains", "", ""])
    file_name = f"{accession}_LivProtAvg_{label}_corrected_{DATE}.tsv"
    write_matrix(file_name, order, columns)
    mean_files.append(file_name)
    count_table[label] = counts

with open(os.path.join(OUT, f"strain_means_number_of_animals_{DATE}.csv"), "w", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["strain", "n_CD+HFD", "n_CD", "n_HFD"])
    for s in [s for s in gn_order if s in count_table["CD+HFD"]] + sorted(set(count_table["CD+HFD"]) - set(gn_order)):
        writer.writerow([s, count_table["CD+HFD"].get(s, 0), count_table["CD"].get(s, 0), count_table["HFD"].get(s, 0)])

with open(os.path.join(OUT, f"case_attribute_changes_{DATE}.csv"), "w", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["animal", "attribute", "GeneNetwork_value", "corrected_value", "basis"])
    writer.writerows(attribute_changes)

with open(os.path.join(OUT, f"data_columns_exchanged_{DATE}.csv"), "w", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["animal", "strain", "diet", "age_days", "sex", "now_carries_the_data_filed_in_GN886_under", "basis"])
    for a in sorted(partner):
        g = attributes[a]
        writer.writerow([a, g["Strain"], g["Tx"], g["Age"], g["Sex"], partner[a], corrections[a]["basis"]])

with open(os.path.join(OUT, f"strain_means_what_changed_{DATE}.csv"), "w", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["dataset", "diet", "strain", "change", "animals_now", "median_absolute_change_log2"])
    writer.writerows(moved)

with open(os.path.join(OUT, f"samples_corrected_{DATE}.csv"), "w", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["animal", "ear_tag", "strain", "diet", "age_days", "sex", "GeneNetwork_strain", "GeneNetwork_diet", "change"])
    for a in animals:
        g = attributes[a]
        change = "data column exchanged with " + partner[a] if a in partner else "; ".join(f"{c[1]} {c[2]} to {c[3]}" for c in attribute_changes if c[0] == a)
        writer.writerow([a, g["EarTag"], strain[row_of[a]], diet[row_of[a]], g["Age"], g["Sex"], g["Strain"], g["Tx"], change])

for extra in ("sample_corrections.csv",):
    shutil.copy(os.path.join(DATA, extra), os.path.join(OUT, f"evidence_strain_reassignments_{DATE}.csv"))
for script in ("check_strain_labels.py", "check_diet_labels.py", "package_for_genenetwork.py"):
    os.makedirs(os.path.join(OUT, "scripts"), exist_ok=True)
    shutil.copy(os.path.join(HERE, script), os.path.join(OUT, "scripts", script))

strain_changes = [c for c in attribute_changes if c[1] == "Strain"]
changed_strains = sorted({m[2] for m in moved if m[1] == "CD+HFD"})
print(f"corrected: {len(partner)} animals in exchanged pairs, {len(strain_changes)} strain changes, {len(DIET_CHANGES)} diet changes")
print(f"strain means, both diets: {len(count_table['CD+HFD'])} strains now; strains whose means moved or vanished: {changed_strains}")
print("moved, by dataset:", {acc: sum(1 for m in moved if m[0] == acc) for acc, *_ in datasets})
json.dump({"reproduction": reproduction, "animals": len(animals), "peptides": len(peptides), "strains": {k: len(v) for k, v in count_table.items()},
           "strain_changes": len(strain_changes), "exchanged": len(partner), "diet_changes": len(DIET_CHANGES), "changed_strains": changed_strains,
           "individual_file": individual_file, "mean_files": mean_files}, open(os.path.join(OUT, "package_summary.json"), "w"), indent=1)
