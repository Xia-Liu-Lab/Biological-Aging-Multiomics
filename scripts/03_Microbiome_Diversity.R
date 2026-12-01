# Biological aging and multi-omics profiling
# Microbiome diversity (Figure 1B-F).
# sgb: preprocessed SGB relative abundances, samples in rows, SGBs in columns.
# metadata: matched participants in the same row order as sgb.
# BA_resid is in years; BA_resid_z and BA_resid_group3 are full-cohort variables.
# Required covariates: BMI, smoke_status, drink_status, log_depth, lipid_drug and HBP_drug.
# Smoking (0/1) and drinking (1/2/3) retain numeric coding for alpha models.
library(vegan)
library(ggplot2)

abundance <- sgb[, colMeans(sgb > 0) > 0.10, drop = FALSE]
meta <- metadata
meta[["BA_resid_group3"]] <- factor(meta[["BA_resid_group3"]], levels = c(
  "residual_younger", "residual_concordant", "residual_older"))

# 1. Alpha diversity. The group term enters the sequential F test first.
alpha_results <- group_plots <- continuous_plots <- list()
for (index in c("shannon", "simpson")) {
  meta[["diversity_index"]] <- diversity(abundance, index = index)
  grouped <- lm(diversity_index ~ BA_resid_group3 + BMI + smoke_status + drink_status, data = meta)
  continuous <- lm(diversity_index ~ BA_resid_z + BMI + smoke_status + drink_status, data = meta)
  group_p <- anova(grouped)["BA_resid_group3", "Pr(>F)"]
  estimate <- coef(summary(continuous))["BA_resid_z", ]
  alpha_results[[index]] <- data.frame(index, group_p, beta_per_SD = estimate[["Estimate"]],
                                       continuous_p = estimate[["Pr(>|t|)"]])
  axis_label <- paste(tools::toTitleCase(index), "index")
  group_plots[[index]] <- ggplot(meta, aes(BA_resid_group3, diversity_index, fill = BA_resid_group3)) +
    geom_boxplot(width = 0.6, outlier.shape = NA) +
    scale_fill_manual(values = c("#65AFC1", "#E8964C", "#E16859"), guide = "none") +
    labs(x = "BA residual group", y = axis_label, subtitle = sprintf("Sequential F test P = %.3f", group_p))

  # The line and 95% CI are unadjusted; the annotation is from the adjusted model.
  continuous_plots[[index]] <- ggplot(meta, aes(BA_resid_z, diversity_index)) +
    geom_point(alpha = 0.4, colour = "#7FB3D5") +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "#2C3E50") +
    labs(x = "BA residual (SD)", y = axis_label,
         subtitle = sprintf("Adjusted beta = %.4f, P = %.3f", estimate[["Estimate"]], estimate[["Pr(>|t|)"]]))
}
alpha_results <- do.call(rbind, alpha_results)

# 2. Bray-Curtis dissimilarity and marginal PERMANOVA.
bray <- vegdist(abundance, method = "bray")
categorical <- c("smoke_status", "drink_status", "lipid_drug", "HBP_drug")
meta[categorical] <- lapply(meta[categorical], factor)
set.seed(20261121)
permanova <- adonis2(bray ~ BA_resid + log_depth + BMI + smoke_status + drink_status +
                       lipid_drug + HBP_drug, data = meta, permutations = 999, by = "margin")

# 3. Dispersion about group spatial medians, using BA residual tertiles.
tertiles <- factor(dplyr::ntile(meta[["BA_resid"]], 3))
dispersion <- betadisper(bray, tertiles, type = "median")
set.seed(20261121)
permdisp <- permutest(dispersion, permutations = 999)

# 4. Principal coordinates of Bray-Curtis dissimilarity.
pco <- cmdscale(bray, k = 2, eig = TRUE)
percent <- 100 * pco[["eig"]][1:2] / sum(pco[["eig"]])
scores <- data.frame(PCoA1 = pco[["points"]][, 1], PCoA2 = pco[["points"]][, 2],
                     BA_resid_z = meta[["BA_resid_z"]])
pcoa_plot <- ggplot(scores, aes(PCoA1, PCoA2, colour = BA_resid_z)) +
  geom_point(alpha = 0.7, size = 1.5) +
  scale_colour_gradient(low = "#DEEBF7", high = "#08306B") +
  labs(x = sprintf("PCoA1 (%.2f%%)", percent[1]), y = sprintf("PCoA2 (%.2f%%)", percent[2]),
       colour = "BA residual (SD)")
