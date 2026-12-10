"""Prepare the Williams et al. 2022 liver proteome for BulkLMM scans with diet and age.

Inputs (in data/), all from GeneNetwork on 10 December 2026:
  EPFL-ETHZ-BXD-LivProtCD-HF-1119.csv         peptide levels (log2), one row per animal; "x" is missing
  BXD-Longevity.geno                           genotypes of every animal in the BXD NIA Longevity Study (mm10)
  traits_EPFL-ETHZ-BXD-LivProtCD-HF-1119.json  gene symbol, chromosome and Mb of each peptide's gene
  case_attributes_BXD-Longevity.json           strain, diet (Tx), age at sacrifice and sex of each animal
  sample_corrections.csv                       animals whose proteome contradicts their GeneNetwork record, with the
                                               corrected strain, diet and age (from check_strain_labels.py and
                                               check_diet_labels.py; Rob, 10 December 2026: "Just fix the 13 that are
                                               wrong using their highest cis eQTLs")

Outputs (in data/prepared/):
  animals.csv     one row per animal kept: id, strain, diet (0 = CD, 1 = HF), age in days, sex, and the strain
                  GeneNetwork gives (it differs from strain for the corrected animals)
  markers.csv     one row per marker kept: name, chromosome, Mb, and how many identical markers it stands for
  peptides.csv    one row per peptide: name, symbol, chromosome, Mb, and the row of markers.csv nearest its gene
  pheno.f64       animals x peptides, 64-bit floats, column-major
  geno.f64        animals x markers kept (B = 0, D = 1, heterozygous = 0.5), column-major
  geno_all.f64    animals x all polymorphic markers, for the kinship matrix
  dims.json       the dimensions of the three matrices

Animals kept: BXD strains only. The parents and both F1 hybrids are left out because every one of their
markers has the same genotype, so they add nothing to a scan.

Corrected animals take the genotypes of an uncorrected animal of their corrected strain. Two pairs of samples
were exchanged; each takes the strain, diet, age and sex of its partner.

Peptides of genes on a chromosome without markers (Y, mitochondrial, or unplaced "Un") get no chromosome,
so that they are counted neither as cis nor as trans.

Markers kept: one marker for each run of neighboring markers with identical genotypes in these animals.
The scan result of a run is the same at each of its markers, so nothing is lost.
"""

import csv
import json
import os
import re

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
OUT = os.path.join(DATA, "prepared")
os.makedirs(OUT, exist_ok=True)

# ---- Step 1: animals with proteome data, and their strain, diet, age and sex ----
attributes = json.load(open(os.path.join(DATA, "case_attributes_BXD-Longevity.json")))["data"]["values"]
attributes_of = {entry["strain"]: entry["case_attributes"] for entry in attributes}

peptide_rows = {}
with open(os.path.join(DATA, "EPFL-ETHZ-BXD-LivProtCD-HF-1119.csv")) as handle:
    reader = csv.reader(handle)
    peptide_names = next(reader)[1:]
    for row in reader:
        if any(value != "x" for value in row[1:]):
            peptide_rows[row[0]] = row[1:]

corrections = {row["animal"]: row for row in csv.DictReader(open(os.path.join(DATA, "sample_corrections.csv")))}
exchanged_with = {a: re.search(r"exchanged with (H\d+)", row["basis"]).group(1) for a, row in corrections.items() if "exchanged with" in row["basis"]}

animals = []
for animal_id in sorted(peptide_rows):
    a = attributes_of[animal_id]
    if not a["Strain"].startswith("BXD"):
        continue
    if "x" in peptide_rows[animal_id]:
        raise SystemExit(f"{animal_id} has missing peptide values")
    strain, diet, age, sex = a["Strain"], a["Tx"], a["Age"], a["Sex"]
    if animal_id in corrections:
        fix = corrections[animal_id]
        if fix["GeneNetwork_strain"] != strain:
            raise SystemExit(f"{animal_id}: the corrections table expects GeneNetwork strain {fix['GeneNetwork_strain']}, found {strain}")
        strain, diet, age = fix["corrected_strain"], fix["corrected_diet"], fix["corrected_age_days"]
        if animal_id in exchanged_with:
            sex = attributes_of[exchanged_with[animal_id]]["Sex"]
    animals.append((animal_id, strain, {"CD": 0, "HF": 1}[diet], float(age), sex, a["Strain"]))

animal_ids = [a[0] for a in animals]
print(f"animals with proteome data: {len(peptide_rows)}; BXD animals kept: {len(animals)} "
      f"in {len(set(a[1] for a in animals))} strains; corrected: {sum(a[0] in corrections for a in animals)}")

pheno = np.array([[float(v) for v in peptide_rows[i]] for i in animal_ids])

# ---- Step 2: genotypes of these animals ----
code = {"B": 0.0, "D": 1.0, "H": 0.5, "U": np.nan}
marker_info, geno_rows = [], []
with open(os.path.join(DATA, "BXD-Longevity.geno")) as handle:
    for line in handle:
        if line.startswith(("@", "#")):
            continue
        fields = line.rstrip("\n").split("\t")
        if fields[0] == "Chr":
            column_of = {name: k for k, name in enumerate(fields)}
            donor_of = {}
            for animal_id, strain_now, *_ in animals:
                if animal_id in corrections:
                    donors = [name for name in fields[4:] if name not in corrections
                              and attributes_of.get(name, {}).get("Strain") == strain_now]
                    donor_of[animal_id] = donors[0]
            keep_columns = [column_of[donor_of.get(i, i)] for i in animal_ids]
            continue
        marker_info.append((fields[1], fields[0], float(fields[3])))
        geno_rows.append([code[fields[k]] for k in keep_columns])

geno = np.array(geno_rows).T  # animals x markers
unknown = int(np.isnan(geno).sum())
print(f"markers in file: {geno.shape[1]}; unknown genotype calls among kept animals: {unknown}")
if unknown:
    # an unknown call takes the mean of the marker; there are few
    column_means = np.nanmean(geno, axis=0)
    rows, cols = np.where(np.isnan(geno))
    geno[rows, cols] = column_means[cols]

polymorphic = geno.std(axis=0) > 0
geno_all = geno[:, polymorphic]
marker_all = [m for m, keep in zip(marker_info, polymorphic) if keep]

# one marker for each run of neighbors with identical genotypes on the same chromosome
first_of_run = [0]
run_length = [1]
for k in range(1, geno_all.shape[1]):
    same_chromosome = marker_all[k][1] == marker_all[first_of_run[-1]][1]
    if same_chromosome and np.array_equal(geno_all[:, k], geno_all[:, first_of_run[-1]]):
        run_length[-1] += 1
    else:
        first_of_run.append(k)
        run_length.append(1)

geno_kept = geno_all[:, first_of_run]
markers = [marker_all[k] for k in first_of_run]
print(f"polymorphic markers: {geno_all.shape[1]}; kept, one per run of identical neighbors: {len(markers)}")

# ---- Step 3: the gene of each peptide, and the kept marker nearest to it ----
annotation = {t["Name"]: t for t in json.load(open(os.path.join(DATA, "traits_EPFL-ETHZ-BXD-LivProtCD-HF-1119.json")))}
marker_chr = np.array([m[1] for m in markers])
marker_mb = np.array([m[2] for m in markers])

peptides = []
for name in peptide_names:
    t = annotation.get(name, {})
    chromosome, mb = str(t.get("Chr") or ""), t.get("Mb")
    nearest = 0  # 0 = no cis marker (gene position unknown, or on a chromosome without markers)
    if chromosome not in set(marker_chr):
        chromosome = ""  # Y, mitochondrial or unplaced: neither cis nor trans can be judged
    if chromosome and mb is not None:
        on_chromosome = np.where(marker_chr == chromosome)[0]
        nearest = int(on_chromosome[np.argmin(np.abs(marker_mb[on_chromosome] - float(mb)))]) + 1
    peptides.append((name, t.get("Symbol") or "", chromosome, "" if mb is None else mb, nearest))
print(f"peptides: {len(peptides)}; with a cis marker: {sum(1 for p in peptides if p[4] > 0)}")

# ---- Step 4: write ----
with open(os.path.join(OUT, "animals.csv"), "w", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["id", "strain", "diet_HF", "age_days", "sex", "strain_GeneNetwork"])
    writer.writerows(animals)
with open(os.path.join(OUT, "markers.csv"), "w", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["marker", "chr", "Mb", "identical_neighbors"])
    writer.writerows([(m[0], m[1], m[2], n) for m, n in zip(markers, run_length)])
with open(os.path.join(OUT, "peptides.csv"), "w", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["peptide", "symbol", "chr", "Mb", "cis_marker_row"])
    writer.writerows(peptides)

pheno.astype("<f8").T.tofile(os.path.join(OUT, "pheno.f64"))        # .T then C order = column-major
geno_kept.astype("<f8").T.tofile(os.path.join(OUT, "geno.f64"))
geno_all.astype("<f8").T.tofile(os.path.join(OUT, "geno_all.f64"))
json.dump({"animals": len(animals), "peptides": len(peptides), "markers": len(markers),
           "markers_all": int(geno_all.shape[1])}, open(os.path.join(OUT, "dims.json"), "w"))

diets = [a[2] for a in animals]
print(f"diet: {diets.count(0)} CD, {diets.count(1)} HF; sex: {sum(a[4] == 'F' for a in animals)} F, "
      f"{sum(a[4] == 'M' for a in animals)} M; age {min(a[3] for a in animals):.0f} to {max(a[3] for a in animals):.0f} days")
strain_diets = {}
for a in animals:
    strain_diets.setdefault(a[1], set()).add(a[2])
print(f"strains on both diets: {sum(len(v) == 2 for v in strain_diets.values())} of {len(strain_diets)}")
