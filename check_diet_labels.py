"""Which diet does each animal's liver proteome say it was on?

Rob's suggestion (10 December 2026): "you may be able to confirm the diet too."

All 315 animals with proteome data are checked, the parents and F1 hybrids included.

For each strain in turn, its animals are set aside, and from the remaining animals:
  1. each peptide is tested for a diet difference (t statistic, with age taken out first);
  2. the peptide with the largest |t| of each protein is kept, and of those the 100 with the largest |t|;
  3. for each animal set aside, each kept peptide gives a log-likelihood ratio for high fat against chow
     (normal distributions with the two diet means and a pooled standard deviation).
The score of an animal is the mean of its 100 ratios: positive says high fat, negative says chow. Peptides
of one animal are correlated, so the score ranks animals; it is not a probability.

Inputs: data/EPFL-ETHZ-BXD-LivProtCD-HF-1119.csv, data/case_attributes_BXD-Longevity.json, data/pride/file_listing.html
Output: results/diet_label_check.csv, and a summary on screen.
"""

import csv
import json
import os
import re

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
RESULTS = os.path.join(HERE, "results")
N_PEPTIDES_USED = 100

# ---- Step 1: animals and peptide levels ----
attributes = {e["strain"]: e["case_attributes"] for e in json.load(open(os.path.join(DATA, "case_attributes_BXD-Longevity.json")))["data"]["values"]}
ids, rows = [], []
with open(os.path.join(DATA, "EPFL-ETHZ-BXD-LivProtCD-HF-1119.csv")) as handle:
    reader = csv.reader(handle)
    peptide_names = next(reader)[1:]
    for row in reader:
        if row[1] != "x":
            ids.append(row[0])
            rows.append([float(v) for v in row[1:]])
levels = np.array(rows)
n_animals = len(ids)
strain = np.array([attributes[i]["Strain"] for i in ids])
high_fat = np.array([attributes[i]["Tx"] == "HF" for i in ids])
age = np.array([float(attributes[i]["Age"]) for i in ids])
protein = np.array([name.split("_")[0] for name in peptide_names])

# age taken out of every peptide (slope from a fit with diet and age)
design = np.column_stack([np.ones(n_animals), high_fat.astype(float), age])
age_slope = np.linalg.lstsq(design, levels, rcond=None)[0][2]
levels = levels - np.outer(age - age.mean(), age_slope)

# ---- Step 2: score each strain's animals from all the other animals ----
score = np.zeros(n_animals)
for s in sorted(set(strain)):
    inside = strain == s
    train_hf = levels[~inside & high_fat]
    train_cd = levels[~inside & ~high_fat]
    mean_hf, mean_cd = train_hf.mean(axis=0), train_cd.mean(axis=0)
    pooled_var = (((train_hf - mean_hf) ** 2).sum(axis=0) + ((train_cd - mean_cd) ** 2).sum(axis=0)) / (len(train_hf) + len(train_cd) - 2)
    t = (mean_hf - mean_cd) / np.sqrt(pooled_var * (1 / len(train_hf) + 1 / len(train_cd)))

    best_of_protein = {}
    for k in np.argsort(-np.abs(t)):
        best_of_protein.setdefault(protein[k], k)
    kept = sorted(best_of_protein.values(), key=lambda k: -abs(t[k]))[:N_PEPTIDES_USED]

    y = levels[np.ix_(inside, kept)]
    ratio = ((y - mean_cd[kept]) ** 2 - (y - mean_hf[kept]) ** 2) / (2 * pooled_var[kept])
    score[inside] = ratio.mean(axis=1)

# ---- Step 3: report ----
pride_diet = {}
listing = open(os.path.join(DATA, "pride", "file_listing.html")).read()
for name in set(re.findall(r'<a href="([^"]+\.wiff)">', listing)):
    m = re.search(r"_(CD|HF)_(?:ET)?0*(\d+)(?:_|\.)", name)
    if m:
        pride_diet.setdefault("H%04d" % int(m.group(2)), set()).add(m.group(1))

predicted = np.where(score > 0, "HF", "CD")
labeled = np.where(high_fat, "HF", "CD")
with open(os.path.join(RESULTS, "diet_label_check.csv"), "w", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["animal", "strain", "age_days", "GeneNetwork_diet", "PRIDE_diet", "proteome_score", "proteome_says", "agrees_with_GeneNetwork"])
    for a in np.argsort(score):
        writer.writerow([ids[a], strain[a], int(age[a]), labeled[a], "/".join(sorted(pride_diet.get(ids[a], []))), round(score[a], 2), predicted[a], "yes" if predicted[a] == labeled[a] else "no"])

print(f"animals: {n_animals}; labeled chow {int((~high_fat).sum())}, high fat {int(high_fat.sum())}")
print(f"score, animals labeled chow: median {np.median(score[~high_fat]):.2f}, range {score[~high_fat].min():.2f} to {score[~high_fat].max():.2f}")
print(f"score, animals labeled high fat: median {np.median(score[high_fat]):.2f}, range {score[high_fat].min():.2f} to {score[high_fat].max():.2f}")
wrong = [a for a in range(n_animals) if predicted[a] != labeled[a]]
print(f"proteome agrees with the GeneNetwork diet for {n_animals - len(wrong)} of {n_animals} animals; it disagrees for:")
for a in sorted(wrong, key=lambda a: -abs(score[a])):
    print(f"   {ids[a]} {strain[a]:9s} age {int(age[a]):4d}  GeneNetwork {labeled[a]}  PRIDE {'/'.join(sorted(pride_diet.get(ids[a], []))) or '-':5s}  score {score[a]:+.2f}")
print("the two animals whose PRIDE and GeneNetwork diets differ:")
for animal in ("H1140", "H1141"):
    a = ids.index(animal)
    print(f"   {animal} {strain[a]} GeneNetwork {labeled[a]}  PRIDE {'/'.join(sorted(pride_diet.get(animal, [])))}  score {score[a]:+.2f} -> proteome says {predicted[a]}")

# ---- Step 4: sex of the animals in the two exchanged samples ----
# H1743 (male in GeneNetwork) and H1822 (female) look exchanged by strain. If so, the sample labeled H1743
# should look female. Males against females among the other animals, the best peptide of each protein,
# the 20 with the largest |t|; positive score says male.
male = np.array([attributes[i]["Sex"] == "M" for i in ids])
pair = np.isin(ids, ["H1743", "H1822"])
train_m, train_f = levels[male & ~pair], levels[~male & ~pair]
mean_m, mean_f = train_m.mean(axis=0), train_f.mean(axis=0)
pooled_var = (((train_m - mean_m) ** 2).sum(axis=0) + ((train_f - mean_f) ** 2).sum(axis=0)) / (len(train_m) + len(train_f) - 2)
t = (mean_m - mean_f) / np.sqrt(pooled_var * (1 / len(train_m) + 1 / len(train_f)))
best_of_protein = {}
for k in np.argsort(-np.abs(t)):
    best_of_protein.setdefault(protein[k], k)
kept = sorted(best_of_protein.values(), key=lambda k: -abs(t[k]))[:20]
sex_score = (((levels[:, kept] - mean_f[kept]) ** 2 - (levels[:, kept] - mean_m[kept]) ** 2) / (2 * pooled_var[kept])).mean(axis=1)
print(f"sex score (positive says male) from {len(train_m)} males and {len(train_f)} females: "
      f"other males {np.round(sex_score[male & ~pair], 1).tolist()}; females median {np.median(sex_score[~male & ~pair]):.1f}, highest {sex_score[~male & ~pair].max():.1f}")
for animal in ("H1743", "H1822"):
    a = ids.index(animal)
    print(f"   {animal}: GeneNetwork sex {attributes[animal]['Sex']}, score {sex_score[a]:+.1f}")
