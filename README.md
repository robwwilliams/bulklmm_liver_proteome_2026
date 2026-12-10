# BulkLMM and the BXD liver proteome

Work done on 10 December 2026 for Rob Williams's review of the BulkLMM draft (Zifan Yu, Gregory Farage, Robert W. Williams, Karl W. Broman and Śaunak Sen). The scripts, results and text here were written by Claude (Fable 5.2) at Rob's request. Please check anything you rely on; section 8 of the commentary gives checks you can run yourself.

The repository holds three things:

1. **A commentary on the draft and on BulkLMM.jl v1.3.0**, for Zifan and Śaunak.
2. **Genome scans of the liver proteome of Williams et al. 2022** (*Cell Systems* 13:43), 32,445 peptides in 265 BXD mice, with diet and age as covariates, with each peptide's cis marker as a cofactor, and for marker × diet interaction.
3. **A check of every animal's strain, diet and sex against its own proteome,** and a corrected data package for GeneNetwork.

The changes to BulkLMM.jl itself are in a separate public fork: [robwwilliams/BulkLMM.jl, branch `cofactor-interaction`](https://github.com/senresearch/BulkLMM.jl/compare/main...robwwilliams:cofactor-interaction). No pull request has been opened.

## Where to start

| To read | File |
|---|---|
| The commentary | [Commentary_BulkLMM_Draft_10Dec2026_v1.md](Commentary_BulkLMM_Draft_10Dec2026_v1.md); Word and PDF copies in [reports/](reports/Commentary_BulkLMM_Draft_10Dec2026_v1/) |
| What was corrected in the data, and why | [packages/ETHZ_BXD_Liver_Proteome_Corrected_10Dec2026_v1/README.md](packages/ETHZ_BXD_Liver_Proteome_Corrected_10Dec2026_v1/README.md) |
| The corrected data | [packages/ETHZ_BXD_Liver_Proteome_Corrected_10Dec2026_v1.zip](packages/ETHZ_BXD_Liver_Proteome_Corrected_10Dec2026_v1.zip) (35 MB; the four data tables are only in the zip) |
| The list of corrected animals | [data/sample_corrections.csv](data/sample_corrections.csv) |
| Scan results, one row per peptide | [results/liver_proteome_peptides.csv](results/liver_proteome_peptides.csv) and [results/liver_proteome_run_record.txt](results/liver_proteome_run_record.txt) |

## Main findings

**Null against Alt.** A "Null" method sets the heritability of each trait once, before any marker is in the model. With several animals per strain, a strong cis effect is then counted as variance between strains, and its LOD score is cut to about a third. For ten strong cis peptides, Null-Grid gives LOD 9.3 to 14.8, Alt-Grid 24.6 to 38.7, and a plain scan of strain means 28.0 to 37.8 ([results/compare_null_alt_strain_means.txt](results/compare_null_alt_strain_means.txt)). The trans, cofactor and interaction scans here are all Null-Grid and have not been rerun with Alt-Grid.

**Trans peaks.** A LOD of 4 is suggestive for one peptide. Across 32,445 peptides, though, the number of peptides with a trans peak of LOD 4 or more (770) is the number that permuting strain genotypes gives by chance (about 766). Real trans signal shows above chance only from about LOD 5 (185 against about 73) and LOD 6 (112 against 6 to 25, depending on how the permutation treats kinship).

**Cis cofactor.** Adding each peptide's cis marker as a cofactor lowers the mean heritability of the strong-cis peptides from 0.77 to 0.24, but adds no trans loci beyond chance.

**Sample identity.** Eighteen of the 315 animals have a proteome that contradicts their record in GeneNetwork. With GeneNetwork's genotype file as the reference:

- Every tested "BXD77" animal is BXD75 (six animals), and every tested "BXD68" animal is BXD34 (two).
- One "BXD27" is BXD99, and five "BXD65" are BXD65b.
- Two pairs of proteome samples were exchanged (H1509 with H1791, H1743 with H1822).
- Two DBA/2J animals recorded on chow were on high fat.

The liver RNA-seq of the same animals (GN877) confirms all nine reassigned animals that have RNA-seq, and shows that the two exchanges are in the proteome only. It has three errors of its own (H0574, H0766, H1054).

GeneNetwork itself has not been changed by this work. The corrections are in the package for its curators.

## Layout

| Path | What it holds |
|---|---|
| `prepare_liver_proteome.py` | Builds `data/prepared/` from the GeneNetwork files and applies `data/sample_corrections.csv` |
| `run_liver_proteome.jl` | The five scans and the permutations of strain genotypes |
| `explore_trans.jl`, `plot_example_peptide.R` | One example peptide, the chance baseline for trans peaks, and the strongest trans peaks |
| `compare_null_alt_strain_means.jl` | Null-Grid against Alt-Grid against strain means |
| `bench_null_exact.jl` | Timing of Null-Exact with v1.3.0 and with the fork (19.6 s and 1.7 s on 2,000 peptides) |
| `check_strain_labels.py`, `check_diet_labels.py`, `check_strain_labels_rnaseq.py` | Strain, diet and sex of each animal from its own data |
| `package_for_genenetwork.py` | Builds the corrected package |
| `results/` | Results with the corrected sample assignments |
| `results/as_labeled/` | The same results with GeneNetwork's records as they stood, for comparison |
| `data/` | Inputs from GeneNetwork and PRIDE (see below) |

## Data that are not in this repository

GitHub refuses files over 100 MB, so the three largest inputs are left out, along with GeneNetwork's three strain-mean files. All come from GeneNetwork's REST API, at `https://genenetwork.org/api/v_pre1/` followed by:

| Save as | Address | Size |
|---|---|---|
| `data/EPFL-ETHZ-BXD-LivProtCD-HF-1119.csv` | `sample_data/EPFL-ETHZ-BXD-LivProtCD-HF-1119.csv` | 272 MB |
| `data/BXD-Longevity.geno` | `genotypes/BXD-Longevity.geno` | 139 MB |
| `data/rnaseq/UTHSC-BXD-Harv_Liv-1019.csv` | `sample_data/UTHSC-BXD-Harv_Liv-1019.csv` | 338 MB |
| `data/gn_strain_means/EPFL-ETHZ-BXD-LivProtAvg-CD-HF-1119.csv` | `sample_data/EPFL-ETHZ-BXD-LivProtAvg-CD-HF-1119.csv` | 35 MB |
| `data/gn_strain_means/EPFL-ETHZ-BXD-LivProtAvg-CD-1119.csv` | `sample_data/EPFL-ETHZ-BXD-LivProtAvg-CD-1119.csv` | 35 MB |
| `data/gn_strain_means/EPFL-ETHZ-BXD-LivProtAvg-HFD-1119.csv` | `sample_data/EPFL-ETHZ-BXD-LivProtAvg-HFD-1119.csv` | 35 MB |

These were downloaded on 10 December 2026. If GeneNetwork's curators apply the corrections, later downloads will differ from the files used here. `data/case_attributes_BXD-Longevity.json` is a copy made on 1 December 2026.

The raw mass spectrometry runs are in PRIDE, [PXD009160](https://www.ebi.ac.uk/pride/archive/projects/PXD009160) (420 runs, about 800 GB). Only the file listing is in `data/pride/`.

## Running it

The Julia scripts need Julia 1.13 and the fork of BulkLMM.jl cloned beside this folder (`Project.toml` points to `../BulkLMM.jl`):

```bash
git clone -b cofactor-interaction https://github.com/robwwilliams/BulkLMM.jl ../BulkLMM.jl
```

The Python scripts need only numpy; the R script needs svglite. Then, in order:

```bash
python3 prepare_liver_proteome.py
julia --project=. -t 12 run_liver_proteome.jl
julia --project=. -t 12 explore_trans.jl
julia --project=. -t 12 compare_null_alt_strain_means.jl
LC_ALL=C.UTF-8 Rscript plot_example_peptide.R
python3 check_strain_labels.py
python3 check_diet_labels.py
python3 check_strain_labels_rnaseq.py
python3 package_for_genenetwork.py
```

`bench_null_exact.jl` was run before the samples were corrected, when the prepared data had 2,691 marker patterns. To run it on the corrected data, change that number on its line 8 to 2,639, and set `BULKLMM_PATH` to the copy of BulkLMM.jl to be timed.

Seeds are fixed. On an Apple M5 Max with 12 threads the five scans take under 10 seconds in all; the permutations take longer.

## Limits

- The strain checks cover the BXD animals. The 50 parental and F1 animals were checked for diet and sex only.
- A few animals are flagged in the package but not changed: weak diet evidence for three, the sex of one, and near-ties between substrains for four.
- Only the animals with proteome or RNA-seq data could be tested. Other animals labeled BXD77 or BXD68 in the BXD-Longevity group are untested.
- Peptides are scanned one by one; they have not been collapsed to proteins.
