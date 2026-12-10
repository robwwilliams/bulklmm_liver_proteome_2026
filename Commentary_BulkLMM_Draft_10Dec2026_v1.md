# Commentary on "BulkLMM: Real-time genome scans for multiple quantitative traits using linear mixed models"

For Zifan Yu and Saunak Sen, on the draft of 9 December 2026. Written by Claude (Fable 5.2, high effort) at Rob Williams's request, 10 December 2026. It goes with Rob's letter.

Everything below can be checked. Section 8 lists the scripts and gives short Julia checks to run against BulkLMM.jl v1.3.0. Nothing has been sent to the BulkLMM.jl repository.

## Summary

1. **The Null methods cut strong LOD scores to about a third in the liver proteome.** For ten top cis pQTLs, Null-Grid gives LOD 9 to 15 where Alt-Grid gives 25 to 39 and a plain scan of strain means gives 28 to 38. At LOD ≥ 6, Null-Grid finds 781 cis peptides and Alt-Grid 1,279. The draft shows agreement only up to a LOD of about 2 (section 1).
2. **Five bugs in v1.3.0,** all fixed with tests in a fork. The largest: effect sizes from the Null methods are not single-marker effects. Fixing it also makes Null-Exact about 11 times faster (section 2).
3. **Two new scans,** written for this review: a cofactor of its own for each trait (its cis marker), and a marker × covariate interaction test (section 3).
4. **The benchmark data need diet and age, and 18 animals carry the wrong strain** in GeneNetwork's individual-level liver proteome (section 4).
5. **Smaller points** on the benchmarks, thresholds, the prior, and the repositories (sections 5 to 7).

## 1. Null against Alt: the main statistical point

**Data.** The liver proteome of Williams et al. 2022, individual level, from GeneNetwork: 265 BXD animals in 51 strains (after the corrections of section 4), 32,445 peptides, 21,056 markers that collapse to 2,639 distinct patterns. Diet and age are covariates. The kinship matrix is 1 between animals of the same strain.

**Ten of the strongest cis pQTLs**, chosen by Rob from a GeneNetwork search of the strain-mean dataset. "Strain means" is a plain regression of 51 strain means on genotype, with no kinship.

| Protein | Peak marker | Null-Grid | Alt-Grid | Strain means | h2, null | h2, alt |
|---|---|---|---|---|---|---|
| Tpmt | Chr13:46.7 | 9.3 | 31.2 | 33.6 | 0.90 | 0.00 |
| Mpst | Chr15:77.9 | 13.2 | 24.6 | 28.0 | 0.90 | 0.35 |
| Cps1 | Chr1:62.8 | 14.8 | 38.7 | 35.9 | 0.95 | 0.00 |
| Cyp3a13 | Chr5:137.9 | 9.5 | 29.2 | 32.2 | 0.90 | 0.00 |
| H2-K | Chr17:33.1 | 14.5 | 32.6 | 35.5 | 0.90 | 0.00 |
| Gpi1 | Chr7:30.5 | 10.6 | 33.6 | 32.1 | 0.95 | 0.00 |
| D2hgdh | Chr1:93.1 | 11.0 | 30.3 | 31.7 | 0.90 | 0.00 |
| Ndufs5 | Chr1:62.8 | 12.5 | 30.9 | 30.6 | 0.95 | 0.30 |
| Cat | Chr2:103.3 | 12.9 | 36.1 | 37.8 | 0.95 | 0.00 |
| Gars | Chr6:54.5 | 12.9 | 31.8 | 33.1 | 0.95 | 0.25 |

**All 32,015 peptides with a cis marker**, by the LOD at that marker:

| Cis LOD | Null-Grid | Alt-Grid | Strain means |
|---|---|---|---|
| ≥ 4 | 1,429 | 1,770 | 1,684 |
| ≥ 6 | 781 | 1,279 | 1,237 |
| ≥ 10 | 146 | 711 | 757 |
| ≥ 20 | 0 | 176 | 211 |

**Why.** A Null method sets h2 once for each trait, before any marker is in the model. With replicate animals in each strain, a large cis effect looks like between-strain variance, so h2 comes out at 0.90 to 0.95. Every marker, the cis marker included, is then tested against that variance. Alt-Grid sets h2 again with the marker in the model, where it falls to zero for most of these peptides.

**What the draft shows instead.**
- The mean absolute difference from GEMMA is averaged over about 20 million trait–marker pairs, nearly all of them null. A value of 0.009 says little about the peaks.
- Figs. 3 and 5 stop at −log10(P) = 3, about LOD 2. Fig. 5 already shows Null-Exact at about 2.6 where GEMMA gives 3.

**Suggestions.**
- Show agreement where it matters: the LOD at each trait's peak, the peak position, and the QTLs gained or lost at a threshold, for Null-Exact, Null-Grid and Alt-Grid against GEMMA.
- Say plainly when a Null method is safe. In data with replicates within strain, or with loci that explain much of the variance, it is not: the "6 seconds" default would lose about 40% of the cis pQTLs at LOD ≥ 6.
- Consider Alt-Grid as the method to recommend for such data. It is still fast (timings on an Apple M5 Max, 12 threads, 32,445 peptides × 2,639 markers × 265 animals):

| Method | h2 grid | Seconds |
|---|---|---|
| Null-Grid | 10 values | 1.6 |
| Null-Grid | 20 values | 1.8 |
| Alt-Grid | 10 values | 11.3 |
| Alt-Grid | 20 values | 20.8 |
| Null-Exact (after the fix in section 2) | – | 18.2 |

- A related weakness of the grid: when the likelihood is flat near zero, Null-Grid can choose h2 = 0 for a trait whose strains clearly differ. One example peptide had 14% of its variance between strains and h2 = 0. The scan then treats 265 animals as independent, and that peptide reached LOD 4 by chance in 27% of permutations, against about 2.4% for the average peptide.

## 2. Bugs in v1.3.0, fixed in a fork

Fork: `github.com/robwwilliams/BulkLMM.jl`, branch `cofactor-interaction`. The full test suite passes (301 checks, 79 of them new). The new tests compare each result with one weighted regression at a time, and they fail on v1.3.0. A pull request is yours for the asking.

| # | What is wrong in v1.3.0 | Evidence | Where |
|---|---|---|---|
| 1 | Effect sizes from `scan` (null) and from `bulkscan` Null-Grid and Null-Exact come from one joint regression on all markers. With more markers than animals that is a minimum-norm solution, so a marker's effect depends on which other markers are scanned. | A marker simulated with effect 1.0: 0.25 when scanned with 199 others, 0.89 when scanned alone. | `bulkscan_helpers.jl` (`wX0 \ wY0`), `scan.jl` (`X00 \ r0`) |
| 2 | Standard errors are missing from Alt-Grid, from Null-Exact when the number of blocks divides the number of traits, and from `scan`. | Output fields differ with `nb`. | `bulkscan.jl` |
| 3 | Alt-Grid with any covariate stops with `DimensionMismatch`. | The covariate count is not passed on after the first h2 value. | `bulkscan.jl:591` |
| 4 | `scan(...; assumption = "alt")` overstates strong LOD scores. It takes the square root of the weights twice and evaluates the null model at the h2 of the alternative. | LOD 10.5 where the direct likelihood ratio and Alt-Grid both give 6.1. | `scan.jl:449` |
| 5 | A marker that the covariates explain completely (a marker that is also a covariate, or a monomorphic one) is not skipped. If its residual is exactly zero the scan stops with "Dividing by zeros"; otherwise its LOD is computed from rounding error. | The scan stopped in simulated recombinant inbred data, for markers identical to a cofactor. The draft says nonzero columns are normalized. | `colDivide!` |

- **The benchmark LOD scores in the draft are not affected.** Null-Grid and Alt-Grid LODs from `bulkscan` matched the direct calculation.
- **The claim of "effect estimates, standard errors" in the software section is affected** (rows 1 and 2).
- **Null-Exact gets faster.** The joint regression in row 1 was a least-squares solve of an n × p matrix for every trait. Without it, Null-Exact on 2,000 peptides fell from 19.6 s to 1.7 s, with identical LOD scores. The Null-Exact times in Table 1 (300 s and 3,282 s) should fall by a similar factor.
- **The correct effect is free:** b = r × ‖y‖ / ‖g‖, from the correlation and the two residual norms already computed.
- One smaller fix: `h2_panel` from Alt-Grid recorded the wrong grid value when the profile likelihood did not rise at every step up to its maximum.

## 3. Two new scans

Both use the matrix products of Null-Grid plus partial correlations, and both match the slow calculation to 1e-8 or better in the tests.

**`bulkscan_cofactor(Y, G, [Z,] K, cofactor)`**: each trait is adjusted for a cofactor of its own, such as its cis marker (your open issue 106). The trait's h2 is chosen under a null model that includes its cofactor.

- It does what it should to h2: for the 781 peptides with a cis LOD ≥ 6, mean h2 fell from 0.77 to 0.24.
- It did not uncover more trans loci in this dataset. Peptides with a trans peak at LOD ≥ 6: 112 without the cofactor and 117 with it, against 6 and 8 by chance.

**`bulkscan_interaction(Y, G, [Z,] K, x)`**: tests whether a marker's effect depends on a covariate such as diet or sex. It returns the 1-d.f. interaction LOD, the 1-d.f. marker LOD, and the 2-d.f. LOD of both.

- Marker × diet in the liver proteome is weak: 23 peptides at LOD ≥ 6 against about 12 by chance.
- A check with the strain as the unit (the difference between diets, 44 strains) shows no excess: 7 against 8 by chance.
- The docstring carries a caution: a single polygenic term does not model polygenic G × E, so the test can be too liberal with replicated strains.

All these scans used Null-Grid, so section 1 applies to them too. Alt-Grid versions would be the next step.

## 4. The benchmark data

**Covariates.** The liver proteome is a diet × age design, and the scans in the draft appear to use neither. With diet and age as covariates the cis counts change little (LOD ≥ 6: 801 without, 781 with), but a benchmark that uses them would show the feature and match how the data will be analyzed.

**Sample size.** The draft has 248 mice from 50 strains. GeneNetwork's individual-level dataset has 315 animals with complete data, as in Williams et al. 2022. Leaving out the parents and F1 hybrids gives 265 animals. The draft should say what removed the others.

**Strain assignments.** Each animal was scored against all 135 BXD strains in the genotype file, using the best cis peptide of each of 260 proteins. The animals of its own labeled strain were left out when the genotype means were estimated. GeneNetwork's genotype file is the reference; 18 animals are reassigned to conform to it.

| Animals | GeneNetwork | Reassigned to | Note |
|---|---|---|---|
| H1085, H2316 | BXD68 | BXD34 | The known BXD34/BXD68 mix-up; GeneNetwork had already corrected four others |
| H0030, H0147, H0148, H0328, H1398, H1866 | BXD77 | BXD75 | Every animal labeled BXD77 |
| H0777 | BXD27 | BXD99 | |
| H1509 ↔ H1791 | BXD70 ↔ BXD24 | exchanged | The proteome says their diets are exchanged too |
| H1743 ↔ H1822 | BXD102 ↔ BXD44 | exchanged | The proteome says their sexes are exchanged too |
| H1707, H1710, H1713, H1790, H1793 | BXD65 | BXD65b | A close call on two proteins; the PRIDE run names agree |

- After the changes, 261 of 265 animals match their strain best; the other four are near-ties between substrains.
- Correcting the first 13 raised the cis count at LOD ≥ 6 from 693 to 783 (Null-Grid).
- Your 248 animals almost certainly include some of these. Rob will send the corrected package, `ETHZ_BXD_Liver_Proteome_Corrected_10Dec2026_v1`: the individual matrix, the three strain-mean matrices, the sample table for all 315 animals, and the evidence for each change.
- In the package the two exchanged pairs are handled by exchanging their data columns, so each animal ID carries its own proteome and its own record stands.
- The liver RNA-seq of the same animals confirms the reassignments: all nine reassigned animals that have RNA-seq match the same new strain there. It also shows that the two exchanges are of proteome samples only, since those animals' RNA-seq matches their records.
- Suheeta Roy, who raised these animals, can check the reassignments against her records.
- Diet was checked the same way and agrees with GeneNetwork for 303 of 315 animals. Two DBA/2J animals (H1140, H1141) are corrected from chow to high fat: the PRIDE run names and their proteomes agree, and GeneNetwork's own diet-specific strain means turn out to have been built with them on high fat. A few weaker cases are flagged in the package's README and left unchanged.

## 5. Other points on the benchmarks

- **The HS benchmark has a floor that is not about h2.** Alt-Grid gives 0.00777 with both 10 and 100 grid values, and the Null methods give 0.0080. Something else separates BulkLMM from GEMMA there: input precision, the kinship matrix, or the conversion from P to LOD.
- **31,152 traits are compared in BXD, against 32,445 in the dataset.** The draft does not say why.
- **GEMMA's cap on the variance ratio** is given as 10^5 in one place and 10^6 in another.
- **The 11,300-fold speedup is not like for like.** BulkLMM ran on 24 threads with loading excluded. GEMMA's threads are not stated, and its time probably includes reading the genotypes for every trait and, unless `-d` and `-u` were used, the eigendecomposition each time.
- **Closest relatives.** R/qtl2's `scan1` uses, as we understand it, the same approach as Null-Exact, and Matrix eQTL accepts one error covariance for all traits, which is Null-Grid with a single bin. The first deserves a benchmark and the second a sentence.
- **Scaling.** A range for "modest sample sizes" would help. The practical limit is memory for the p × m matrix of LOD scores (17 GB for HS), not n. The sample size adds one eigendecomposition and then scales linearly.

## 6. Thresholds, permutations and the prior

- **P values from chi-square are too liberal** at n = 80, and more so with 265 animals from 51 strains.
- **Permutation is in the abstract, but the Results show none,** and it covers one trait at a time. Either show a result or soften the claim.
- **Across many traits, a fixed LOD threshold misleads.** In the liver proteome, 770 peptides have a trans peak at LOD ≥ 4, and permuting strain genotypes gives about 765. At LOD ≥ 6 it is 112 against 6. A fast count of what chance gives, with the strain as the unit, would be a useful feature.
- **The prior.**
  - The benchmarks do not say whether it was on; the default in `bulkscan` is off.
  - The boundary problem is rare in the package's own example: 1 of the first 2,000 traits, with a positive definite kinship matrix (smallest eigenvalue 0.021).
  - In Fig. 1b the prior moves the alternative estimate from 0.999 to 0.772, which is not "weakly informative" there.
  - One prior scale serves all traits (your issue 93), so the traits must be standardized.

## 7. Repositories and text

**Repositories.**
- `github.com/senresearch/bulklmm-paper-supplement` returns "not found". It needs to be public before posting.
- The Zenodo DOI is still to come.
- The draft does not give the BulkLMM.jl version used for the benchmarks.
- "Command-line workflows" are claimed, while issue 110 asks for an example of one.

**Text, in addition to the notes in Rob's letter.**
- The Datasets section already cites Williams et al. 2022 (*Cell Systems* 13:43) for the liver proteome; only the Introduction still cites Ashbrook et al. 2021.
- The reference entries for Williams 2022, Munro 2022 and Teng 2026 lack journal names.
- The abstract should say that the method needs complete data matrices; at present only the Limitations section does.
- Missing data (Rob's suggestion): scan once per missingness pattern, with results streaming from the most common pattern to the least. Each pattern needs only its own kinship decomposition, so the cost grows with the number of patterns and not with the number of traits.

## 8. How to check

**Scripts and results** are in the folder `BulkLMM_work/`, which Rob can share: `prepare_liver_proteome.py`, `run_liver_proteome.jl`, `compare_null_alt_strain_means.jl`, `explore_trans.jl`, `check_strain_labels.py`, `check_diet_labels.py`, with run records in `results/`. The data come from the GeneNetwork API (`sample_data/EPFL-ETHZ-BXD-LivProtCD-HF-1119.csv` and `genotypes/BXD-Longevity.geno`).

**Section 2 on v1.3.0, simulated data, about a minute:**

```julia
using BulkLMM, Random
Random.seed!(1); n, p = 60, 200
G = Float64.(rand(n, p) .> 0.5); K = calcKinship(G)
Y = randn(n, 6); Y[:, 1] .+= G[:, 10]; y = Y[:, 1:1]

scan(y, G, K).b[10], scan(y, G[:, 10:10], K).b[1]     # row 1: these two should be equal
keys(bulkscan(Y, G, K; method = "null-exact", nb = 1)) # row 2: no SE
bulkscan(Y, G, randn(n, 1), K; method = "alt-grid")    # row 3: DimensionMismatch
```

Rows 4 and 5 need linked markers and a heritable trait with a strong locus. The test file `test/cofactor_interaction_test.jl` in the fork simulates both: it compares `scan(...; assumption = "alt")` with the likelihood ratio on a fine grid, and scans with a marker as a covariate.

**Section 1 on your own copy of the liver data:** compare `bulkscan(...; method = "null-grid")` with `method = "alt-grid"` for the *Cat* peptide `P24270_FSTVTGESGSADTVRDPR_3` at its peak on Chr 2 near 103.3 Mb, with diet and age as covariates. We get 12.9 and 36.1.
