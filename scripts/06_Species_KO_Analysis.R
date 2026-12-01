# Biological aging and multi-omics profiling
# Analysis: species-specific KO coverage and associations.
# Corresponding results: Figures S7-S8 and Tables S7-S10.
# Participant-level data require authorized access.
# selected: M4 component hits from the SGB association analysis.
# annotation: SGB and species labels.
# ko: species-stratified table with KO, genus, species and sample columns.
# sgb: samples x SGBs, relative abundance in percent.
# metadata: sample rows with full-cohort standardized BA_resid_z.
# Sample column names in ko match row names in sgb and metadata.
library(ggplot2)
library(mgcv)

# Match species names and the verified synonym in the KO annotation.
core <- unique(as.character(selected[["feature"]]))
species <- as.character(annotation[["species"]][match(core, annotation[["SGB"]])])
ko_species <- species
ko_species[species %in% "Anaerobutyricum_hallii"] <- "Eubacterium_hallii"
ko_species[!ko_species %in% ko[["species"]]] <- NA_character_
species_map <- data.frame(SGB = core, species, ko_species)
matched <- subset(species_map, !is.na(ko_species))
ids <- setdiff(names(ko), c("KO", "genus", "species"))
exposure <- metadata[ids, "BA_resid_z", drop = TRUE]

coverage <- detection <- abundance <- list()
for (i in seq_len(nrow(matched))) {
  sp <- matched[["ko_species"]][i]
  rows <- which(ko[["species"]] == sp)
  mat <- as.matrix(ko[rows, ids, drop = FALSE])
  rownames(mat) <- ko[["KO"]][rows]
  pct <- sgb[ids, matched[["SGB"]][i], drop = TRUE]
  carriers <- pct > 0
  coverage[[sp]] <- data.frame(species = sp, log_SGB = log10(pct[carriers]),
                               fraction = colMeans(mat[, carriers, drop = FALSE] > 0))

  # The threshold is 0.01 percent on the input scale. Both models adjust for SGB abundance.
  keep <- pct > .01
  d <- data.frame(BA_resid_z = exposure[keep], log_SGB = log10(pct[keep]))
  for (j in seq_len(nrow(mat))) {
    d[["y"]] <- mat[j, keep]
    n_pos <- sum(d[["y"]] > 0)
    n_neg <- sum(d[["y"]] == 0)
    key <- rownames(mat)[j]
    if (min(n_pos, n_neg) >= 10) {
      fit <- glm(I(y > 0) ~ BA_resid_z + log_SGB, data = d, family = binomial())
      cf <- coef(summary(fit))["BA_resid_z", ]
      if (isTRUE(fit[["converged"]]) && all(is.finite(cf))) {
        detection[[length(detection) + 1L]] <- data.frame(species = sp, KO = key,
          n = nrow(d), n_pos, n_neg, beta = cf[1], OR = exp(cf[1]),
          lower = exp(cf[1] - 1.96 * cf[2]), upper = exp(cf[1] + 1.96 * cf[2]), p = cf[4])
      }
    }
    if (n_pos >= 30 && length(unique(d[["y"]][d[["y"]] > 0])) >= 2) {
      fit <- lm(log10(y) ~ BA_resid_z + log_SGB, data = d, subset = y > 0)
      cf <- coef(summary(fit))["BA_resid_z", ]
      if (all(is.finite(cf))) {
        half <- qt(.975, df.residual(fit)) * cf[2]
        abundance[[length(abundance) + 1L]] <- data.frame(species = sp, KO = key,
          n = n_pos, beta = cf[1], lower = cf[1] - half, upper = cf[1] + half, p = cf[4])
      }
    }
  }
}

coverage <- do.call(rbind, coverage)
coverage_plot <- ggplot(coverage, aes(log_SGB, fraction, colour = species)) +
  geom_point(alpha = .4) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), se = TRUE) +
  geom_vline(xintercept = log10(.01), linetype = 2) +
  facet_wrap(~ species) +
  labs(x = "Log10 SGB relative abundance (%)", y = "Fraction of reference KOs detected")

# Control FDR within each species and model component separately.
within_species_bh <- function(rows) {
  d <- do.call(rbind, rows)
  d[["q"]] <- with(d, ave(p, species, FUN = function(p) p.adjust(p, "BH")))
  d
}
detection <- within_species_bh(detection)
abundance <- within_species_bh(abundance)
ko_plot <- function(d, x_label) {
  ggplot(d, aes(beta, -log10(q))) +
    geom_point(aes(colour = cut(q, c(-Inf, .05, .20, Inf), right = FALSE))) +
    geom_vline(xintercept = 0, linetype = 2) +
    geom_hline(yintercept = -log10(c(.05, .20)), linetype = c(2, 3)) +
    facet_wrap(~ species) +
    labs(x = x_label, y = "-log10(within-species BH q)", colour = "BH q")
}
detection_plot <- ko_plot(detection, "Log odds ratio per SD higher BA residual")
abundance_plot <- ko_plot(abundance, "Change in log10 KO abundance per SD higher BA residual")

# The revised analysis reused the archived enrichment results for the matched species.
pathways <- gsea_revised[gsea_revised[["Species"]] %in% matched[["ko_species"]], ]
enriched_pathways <- subset(pathways, padj < .05)
