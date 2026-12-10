# ETHZ BXD Liver Proteome, corrected sample assignments

Version 1, 10 December 2026 (README extended the same day with the RNA-seq check; the data files are unchanged). Prepared for Rob Williams by Claude (Fable 5.2). For Evan Williams, Arthur Centeno and Saunak Sen.

## What this is

The liver proteome of Williams et al. 2022 (*Cell Systems* 13:43) as GeneNetwork holds it, with 20 animal records corrected. The proteomics was done at ETHZ only, so "EPFL" is dropped from the name here and should be dropped from the dataset names in GeneNetwork (Rob Williams, 10 December 2026). The dataset identifiers in the table are GeneNetwork's present ones. The peptide values themselves are unchanged: 32,445 peptides for 315 animals. What changes is which animal, strain and diet each column belongs to, and so the strain means.

| GeneNetwork dataset | Content | File here |
|---|---|---|
| GN886, EPFL-ETHZ-BXD-LivProtCD-HF-1119 | individual animals | `GN886_LivProt_Individual_CD-HFD_corrected_10Dec2026.tsv` |
| GN887, EPFL-ETHZ-BXD-LivProtAvg-CD-HF-1119 | strain means, both diets | `GN887_LivProtAvg_CD+HFD_corrected_10Dec2026.tsv` |
| GN888, EPFL-ETHZ-BXD-LivProtAvg-CD-1119 | strain means, chow | `GN888_LivProtAvg_CD_corrected_10Dec2026.tsv` |
| GN889, EPFL-ETHZ-BXD-LivProtAvg-HFD-1119 | strain means, high fat | `GN889_LivProtAvg_HFD_corrected_10Dec2026.tsv` |

Each matrix is tab-delimited, one row per peptide (the GeneNetwork record name in the first column, `ProbeSet`) and one column per animal or strain. Values are log2, as in GeneNetwork.

## What was wrong

GeneNetwork's genotype file (BXD-Longevity.geno) is taken as the reference. Each animal's proteome was scored against all 135 BXD strains in that file, using the best cis peptide of each of 260 proteins with strong cis effects. The animals of its own labeled strain were left out when the genotype means were estimated, so a wrong label could not support itself. Diet and sex were checked from the proteome in the same leave-one-strain-out way.

| Animals | In GeneNetwork | Corrected | Kind of change |
|---|---|---|---|
| H1085, H2316 | BXD68 | BXD34 | strain (GeneNetwork already has four other former BXD68 animals as BXD34) |
| H0030, H0147, H0148, H0328, H1398, H1866 | BXD77 | BXD75 | strain (every animal labeled BXD77) |
| H0777 | BXD27 | BXD99 | strain |
| H1707, H1710, H1713, H1790, H1793 | BXD65 | BXD65b | strain (a close call on two proteins; the PRIDE run names say BXD65b) |
| H1509 and H1791 | BXD70 HF and BXD24 CD | data exchanged | the two samples were exchanged; strain and diet both fit the partner |
| H1743 and H1822 | BXD102 male and BXD44 female | data exchanged | the two samples were exchanged; strain and sex both fit the partner |
| H1140, H1141 | DBA/2J on CD | DBA/2J on HF | diet (PRIDE run names and proteome agree; see the check below) |

After the changes, 261 of the 265 BXD animals match their own strain best, and the other four are near-ties between substrains.

## Animal or sample? The liver RNA-seq answers

A wrong strain can belong to the animal, and then every dataset from that animal is affected, or only to the proteome sample. The same check was run on the liver RNA-seq of the same animals (GN877, UTHSC BXD Liver RNA-Seq (Oct19) TPM Log2; 244 BXD animals, the best cis transcript of each of 1,401 genes), with GeneNetwork's records as they stand.

- **The strain changes belong to the animals.** All nine reassigned animals that have RNA-seq match the same new strain there: H2316 (BXD34), H0777 (BXD99), H1398 and H1866 (BXD75), and H1707, H1710, H1713, H1790, H1793 (BXD65b). The other five have no RNA-seq.
- **The two exchanges belong to the proteome samples only.** The RNA-seq of H1509, H1791 and H1822 matches their GeneNetwork strain (H1743 has no RNA-seq). So the animals' records are right, and only their proteome columns are exchanged.
- **The RNA-seq has three errors of its own.** The RNA-seq of H0574 (BXD69) matches BXD79, of H0766 (BXD34) matches BXD53, and of H1054 (BXD34) matches BXD32. Their proteomes match their GeneNetwork strain, so these are RNA-seq sample errors in GN877, and probably in GN843, the earlier version of the same data.
- **A wider question for the colony records.** Every animal labeled BXD77 that could be tested (six) is BXD75, and both tested animals labeled BXD68 are BXD34. The BXD-Longevity group has 36 animals labeled BXD77 and 23 labeled BXD68, most of them in the lifespan cohort, where there is no molecular data to test them.

## What to change in GeneNetwork

1. **GN886, individual data.** Exchange the data of H1509 with H1791, and of H1743 with H1822 (`data_columns_exchanged_10Dec2026.csv`). The corrected matrix here already has this done; all other columns are identical to GeneNetwork's.
2. **Case attributes of the group BXD-Longevity.** Fourteen changes of `Strain` and two of `Tx` (`case_attribute_changes_10Dec2026.csv`).
3. **Genotypes of the group BXD-Longevity.** The fourteen animals with a new strain need that strain's genotypes in BXD-Longevity.geno.
4. **GN887, GN888, GN889, strain means.** Replace with the three matrices here.
   - BXD68 and BXD77 disappear: no animal of either strain remains.
   - BXD75 appears in the chow dataset.
   - Ten other strains change in GN887: BXD24, BXD27, BXD34, BXD44, BXD65, BXD65b, BXD70, BXD75, BXD99, BXD102.
   - Every other strain carries GeneNetwork's present values, character for character.
   - `strain_means_what_changed_10Dec2026.csv` lists each change; `strain_means_number_of_animals_10Dec2026.csv` gives the animals behind each mean.

5. **GN877 (and GN843), liver RNA-seq.** Three samples carry another animal's RNA: H0574, H0766 and H1054 (`strain_label_check_rnaseq_10Dec2026.csv`). Which animals they came from is not known, so the safe step is to remove these three columns until Suheeta can trace them. The strain means built from the RNA-seq need the same care, and also the fourteen strain changes of item 2.
6. **Dataset names.** Remove "EPFL" from the four names: "EPFL/ETHZ BXD Liver Proteome CD-HFD (Nov19)" becomes "ETHZ BXD Liver Proteome CD-HFD (Nov19)", and likewise for CD+HFD, CD and HFD. Whether the short identifiers (EPFL-ETHZ-BXD-LivProt...) can change without breaking links is for Arthur to judge.

## Checks

- **The method reproduces GeneNetwork.** Strain means computed from the uncorrected records match GN887 for all 57 strains to the third decimal, and GN888 and GN889 for every strain except DBA/2J.
- **DBA/2J settles the diet question.** With H1140 and H1141 on high fat, the DBA/2J means equal the ones GN888 and GN889 already hold. So the strain-mean datasets were built with these two animals on high fat, and only their `Tx` attribute is wrong.
- **The corrections raise the cis signal.** With the first 13 animals corrected, peptides with a cis LOD of 6 or more went from 693 to 783.
- **Evidence for each animal** is in `evidence_strain_reassignments_10Dec2026.csv`, and the scripts are in `scripts/`.

## Flagged, not changed

For Suheeta Roy, who raised these animals, to check against her records.

- **Diet:** the proteomes of H0235 (BXD60, CD), H0699 (BXD48a, HF) and H1860 (BXD73, CD) lean toward the other diet, less strongly than the cases above.
- **Sex:** H2132 (BXD50) is labeled male and its proteome looks female.
- **Substrain:** H1766 and H1787 (BXD65) lean weakly toward BXD65b; H0184 (BXD73b) ties with BXD73a; H1945 (BXD87) ties with BXD194.
- **Not checked for strain:** the 50 parental and F1 animals, where the cis method does not apply as it stands.

## Files

- `samples_corrected_10Dec2026.csv`: all 315 animals with corrected strain and diet beside GeneNetwork's.
- `case_attribute_changes_10Dec2026.csv`, `data_columns_exchanged_10Dec2026.csv`: the changes, with the basis for each.
- `evidence_strain_reassignments_10Dec2026.csv`: cis pQTL scores for each reassigned animal.
- `strain_means_what_changed_10Dec2026.csv`, `strain_means_number_of_animals_10Dec2026.csv`.
- `strain_label_check_rnaseq_10Dec2026.csv`: the RNA-seq check, every animal, beside the proteome's reassignment.
- `scripts/`: `check_strain_labels.py`, `check_diet_labels.py`, `check_strain_labels_rnaseq.py`, `package_for_genenetwork.py`.
