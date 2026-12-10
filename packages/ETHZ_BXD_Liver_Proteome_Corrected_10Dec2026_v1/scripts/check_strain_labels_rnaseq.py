"""Which strain does each animal's liver RNA-seq say it is? The same check as check_strain_labels.py, on a
second kind of data from the same animals.

Why: a wrong strain in the proteome can belong to the animal (then its RNA-seq shows it too, and the animal's
record in GeneNetwork should change for every dataset) or only to the proteome sample (then the RNA-seq agrees
with the record, and only the proteome data should move).

Data: GN877, UTHSC BXD Liver RNA-Seq (Oct19) TPM Log2, group BXD-Longevity, with GeneNetwork's records as
they stand (no corrections applied).

Method, for each BXD animal with RNA-seq:
  1. Transcripts with a strong cis effect: LOD >= 10 in a plain regression of the transcript (diet and age
     taken out) on the genotype at the marker nearest its gene. The best transcript of each gene is kept.
  2. For each kept transcript, a log-likelihood ratio for D against B, from the B and D means of the animals
     of all other strains.
  3. Every strain in the genotype file is scored by adding the ratios with the sign of its own genotype.

Inputs: data/rnaseq/, data/BXD-Longevity.geno, data/case_attributes_BXD-Longevity.json, data/sample_corrections.csv
Output: results/strain_label_check_rnaseq.csv and a summary on screen.
"""

import csv
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
RESULTS = os.path.join(HERE, "results")
DATASET = "UTHSC-BXD-Harv_Liv-1019"
MIN_CIS_LOD = 10.0

# ---- Step 1: animals and transcript levels ----
attributes = {e["strain"]: e["case_attributes"] for e in json.load(open(os.path.join(DATA, "case_attributes_BXD-Longevity.json")))["data"]["values"]}
ids, rows = [], []
with open(os.path.join(DATA, "rnaseq", DATASET + ".csv")) as handle:
    reader = csv.reader(handle)
    transcripts = next(reader)[1:]
    for row in reader:
        if row[1] != "x" and attributes[row[0]]["Strain"].startswith("BXD"):
            ids.append(row[0])
            rows.append([float(v) for v in row[1:]])
levels = np.array(rows)
n_animals = len(ids)
label = np.array([attributes[i]["Strain"] for i in ids])
design = np.column_stack([np.ones(n_animals), [attributes[i]["Tx"] == "HF" for i in ids], [float(attributes[i]["Age"]) for i in ids]]).astype(float)
print(f"BXD animals with RNA-seq: {n_animals} in {len(set(label))} strains; transcripts: {len(transcripts)}")

# ---- Step 2: genotypes of these animals and of one animal of every strain ----
code = {"B": 0.0, "D": 1.0, "H": 0.5, "U": np.nan}
marker_chr, marker_mb, genotype_rows = [], [], []
with open(os.path.join(DATA, "BXD-Longevity.geno")) as handle:
    for line in handle:
        if line.startswith(("@", "#")):
            continue
        fields = line.rstrip("\n").split("\t")
        if fields[0] == "Chr":
            columns = fields[4:]
            strain_of_column = [attributes.get(c, {}).get("Strain", "") for c in columns]
            strains = sorted({s for s in strain_of_column if s.startswith("BXD")})
            wanted = [columns.index(i) for i in ids] + [strain_of_column.index(s) for s in strains]
            continue
        marker_chr.append(fields[0])
        marker_mb.append(float(fields[3]))
        calls = fields[4:]
        genotype_rows.append([code[calls[k]] for k in wanted])
genotypes = np.array(genotype_rows)                # markers x (animals + strains)
own = genotypes[:, :n_animals].T                   # animals x markers
of_strain = genotypes[:, n_animals:].T             # strains x markers
marker_chr, marker_mb = np.array(marker_chr), np.array(marker_mb)
print(f"markers: {len(marker_mb)}; strains scored: {len(strains)}")

# ---- Step 3: the best strong-cis transcript of each gene ----
annotation = {t["Name"]: t for t in json.load(open(os.path.join(DATA, "rnaseq", f"traits_{DATASET}.json")))}
nearest = np.full(len(transcripts), -1)
for k, name in enumerate(transcripts):
    t = annotation.get(name, {})
    if t.get("Chr") and t.get("Mb") is not None:
        on_chromosome = np.where(marker_chr == str(t["Chr"]))[0]
        if len(on_chromosome):
            nearest[k] = on_chromosome[np.argmin(np.abs(marker_mb[on_chromosome] - float(t["Mb"])))]

adjusted = levels - design @ np.linalg.lstsq(design, levels, rcond=None)[0]
usable = np.where((nearest >= 0) & (levels.std(axis=0) > 0))[0]
g = own[:, nearest[usable]]
g = np.where(np.isnan(g), np.nanmean(g, axis=0), g)
g = g - g.mean(axis=0)
y = adjusted[:, usable] - adjusted[:, usable].mean(axis=0)
with np.errstate(divide="ignore", invalid="ignore"):
    r_squared = (g * y).sum(axis=0) ** 2 / ((g**2).sum(axis=0) * (y**2).sum(axis=0))
simple_cis_lod = np.zeros(len(transcripts))
simple_cis_lod[usable] = np.nan_to_num(-(n_animals / 2) * np.log10(1 - r_squared))

best_of_gene = {}
for k in np.where(simple_cis_lod >= MIN_CIS_LOD)[0]:
    gene = annotation[transcripts[k]].get("Symbol") or transcripts[k]
    if gene not in best_of_gene or simple_cis_lod[k] > simple_cis_lod[best_of_gene[gene]]:
        best_of_gene[gene] = k
chosen = np.array(sorted(best_of_gene.values()))
chosen_levels = adjusted[:, chosen]
chosen_own = own[:, nearest[chosen]]
chosen_strain = of_strain[:, nearest[chosen]]
print(f"transcripts used: {len(chosen)} (one per gene, simple cis LOD >= {MIN_CIS_LOD:g})")

# ---- Step 4: log-likelihood ratio of D against B, leaving the animal's own labeled strain out ----
ratio = np.zeros_like(chosen_levels)
for s in set(label):
    inside = label == s
    yo, go = chosen_levels[~inside], chosen_own[~inside]
    is_b, is_d = go == 0, go == 1
    mean_b = (yo * is_b).sum(axis=0) / is_b.sum(axis=0)
    mean_d = (yo * is_d).sum(axis=0) / is_d.sum(axis=0)
    pooled_var = ((((yo - mean_b) ** 2) * is_b).sum(axis=0) + (((yo - mean_d) ** 2) * is_d).sum(axis=0)) / (is_b.sum(axis=0) + is_d.sum(axis=0) - 2)
    yi = chosen_levels[inside]
    ratio[inside] = ((yi - mean_b) ** 2 - (yi - mean_d) ** 2) / (2 * pooled_var)

sign = np.where(np.isin(chosen_strain, (0.0, 1.0)), 2 * chosen_strain - 1, 0.0)
score = ratio @ sign.T  # animals x strains

# ---- Step 5: report, beside the proteome's reassignments ----
proteome_fix = {r["animal"]: r for r in csv.DictReader(open(os.path.join(DATA, "sample_corrections.csv")))}
out_rows, mismatches = [], []
for a in range(n_animals):
    order = np.argsort(-score[a])
    best = strains[order[0]]
    k_label = strains.index(label[a])
    differ = int((chosen_strain[order[0]] != chosen_strain[k_label]).sum())
    margin = round(float(score[a, order[0]] - score[a, k_label]), 1)
    fix = proteome_fix.get(ids[a], {})
    row = [ids[a], label[a], best, round(float(score[a, order[0]]), 1), round(float(score[a, k_label]), 1), margin, differ, fix.get("corrected_strain", "")]
    out_rows.append(row)
    if best != label[a] and differ > 0:
        mismatches.append(row)
with open(os.path.join(RESULTS, "strain_label_check_rnaseq.csv"), "w", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["animal", "GeneNetwork_strain", "best_match_RNAseq", "best_score", "score_of_GeneNetwork_strain", "margin", "genes_where_they_differ", "proteome_reassigned_to"])
    writer.writerows(out_rows)

print(f"RNA-seq best match is the GeneNetwork strain (or a strain identical at these markers) for {n_animals - len(mismatches)} of {n_animals} animals")
print("animals whose RNA-seq matches another strain better (animal, GeneNetwork, RNA-seq best, margin, genes that differ, proteome reassigned to):")
for r in sorted(mismatches, key=lambda r: -r[5]):
    print(f"   {r[0]}  {r[1]:7s} -> {r[2]:7s}  margin {r[5]:7.1f}  differ {r[6]:4d}  proteome: {r[7] or '-'}")
print("the animals the proteome reassigned, in the RNA-seq:")
with_rna = {r[0]: r for r in out_rows}
for animal, fix in sorted(proteome_fix.items()):
    if animal in with_rna:
        r = with_rna[animal]
        verdict = "same as proteome" if r[2] == fix["corrected_strain"] else ("agrees with GeneNetwork" if r[5] == 0 or r[2] == r[1] else "other")
        print(f"   {animal}  GeneNetwork {r[1]:7s} proteome {fix['corrected_strain']:7s} RNA-seq best {r[2]:7s} margin over GeneNetwork strain {r[5]:7.1f}  -> {verdict}")
    else:
        print(f"   {animal}  GeneNetwork {fix['GeneNetwork_strain']:7s} proteome {fix['corrected_strain']:7s} no RNA-seq")
