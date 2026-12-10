# LOD profile of the example peptide (Sfxn2, Q925N2_DRNQNELGHSQR_3) from explore_trans.jl:
# diet and age as covariates (scan 2), and with the peptide's cis marker added as a cofactor (scan 3).
# The two horizontal lines are genome-wide thresholds for the trans peak of this one peptide, from 2,000
# permutations of strain genotypes: suggestive (P = 0.63) and significant (P = 0.05).
#
# Run from this folder:  LC_ALL=C.UTF-8 Rscript plot_example_peptide.R
library(svglite)

profile <- read.csv("results/example_peptide_profile.csv", stringsAsFactors = FALSE)
info <- read.csv("results/example_peptide_info.csv", stringsAsFactors = FALSE)

chromosomes <- c(1:19, "X")
profile <- profile[profile$chr %in% chromosomes, ]
chromosome_length <- sapply(chromosomes, function(c) max(profile$Mb[profile$chr == c]))
chromosome_start <- c(0, cumsum(chromosome_length + 15))[seq_along(chromosomes)]
names(chromosome_start) <- chromosomes
profile$position <- chromosome_start[profile$chr] + profile$Mb
gene_position <- chromosome_start[as.character(info$gene_chr)] + info$gene_Mb

color_diet_age <- "#444444"
color_with_cis <- "#b3261e" # not one of the fixed group colors (blue is the high-fat diet)

svglite("results/example_peptide_profile.svg", width = 183 / 25.4, height = 70 / 25.4)
par(family = "Arial", mar = c(3.2, 3.4, 0.6, 0.6), mgp = c(2.1, 0.6, 0), cex = 0.75, las = 1, xaxs = "i")
plot(NA, xlim = c(0, max(profile$position) + 5), ylim = c(0, 6.6), xlab = "Chromosome", ylab = "LOD", axes = FALSE)
for (k in seq(2, length(chromosomes), by = 2)) {
  rect(chromosome_start[k], 0, chromosome_start[k] + chromosome_length[k], 6.6, col = "#f2f2f2", border = NA)
}
abline(h = c(info$suggestive, info$significant), lty = c(3, 2), col = "#999999")
text(max(profile$position), info$suggestive + 0.13, "suggestive, one peptide", adj = 1, col = "#777777")
text(max(profile$position), info$significant + 0.13, "significant, one peptide", adj = 1, col = "#777777")
for (c in chromosomes) {
  rows <- profile$chr == c
  lines(profile$position[rows], profile$LOD_diet_age[rows], col = color_diet_age, lwd = 1)
  lines(profile$position[rows], profile$LOD_diet_age_cis[rows], col = color_with_cis, lwd = 1)
}
points(gene_position, 0, pch = 17, cex = 1.1)
text(gene_position, 0.32, "gene", adj = 0.5)
axis(1, at = chromosome_start + chromosome_length / 2, labels = chromosomes, tick = FALSE, cex.axis = 0.85)
axis(2, at = 0:6)
legend("topleft", legend = c("diet and age", "diet, age and cis marker"), col = c(color_diet_age, color_with_cis), lwd = 1, bty = "n", inset = c(0.01, 0))
dev.off()
