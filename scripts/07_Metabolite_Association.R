# Biological aging and multi-omics profiling
# Analysis: plasma metabolite associations with BA residual.
# Corresponding results: Figures 3A-E, S9-S10 and Tables S11-S12.
# Participant-level data require authorized access.
# metabolites: samples x 848 QC-passing metabolites.
# metadata contains matched participants in the same row order.
# BA_resid is in years; BA_resid_z is standardized in the full cohort.
# sex: 1 = male, 2 = female.
library(ggplot2)

adjust <- c("BMI", "smoke_status", "drink_status", "lipid_drug", "HBP_drug")
models <- list(M0 = character(), M1 = adjust[1], M2 = adjust[1:3], M3 = adjust)
md <- metadata
md[adjust[-1]] <- lapply(md[adjust[-1]], factor)
md[["sex"]] <- factor(md[["sex"]], levels = c(2, 1), labels = c("Female", "Male"))
Y <- log2(as.matrix(metabolites))

metabolite_slopes <- function(rows, predictors, target) {
  d <- droplevels(md[rows, , drop = FALSE])
  formula <- reformulate(predictors, "y")
  do.call(rbind, lapply(colnames(Y), function(id) {
    d[["y"]] <- Y[rows, id]
    fit <- lm(formula, data = d)
    cf <- coef(summary(fit))[target, ]
    half <- qt(.975, df.residual(fit)) * cf[2]
    data.frame(metabolite = id, n = nobs(fit), beta = cf[1], se = cf[2],
               lower = cf[1] - half, upper = cf[1] + half, p = cf[4], row.names = NULL)
  }))
}

keep <- complete.cases(md[c("BA_resid", adjust)])
main <- do.call(rbind, lapply(names(models), function(m) {
  z <- metabolite_slopes(keep, c("BA_resid", models[[m]]), "BA_resid")
  transform(z, model = m, q = p.adjust(p, "BH"))
}))
m3_hits <- subset(main, model == "M3" & q < .05)[["metabolite"]]
comparison <- merge(subset(main, model == "M0"), subset(main, model == "M3"),
                    by = "metabolite", suffixes = c("_M0", "_M3"))
volcano <- ggplot(main, aes(beta, -log10(q), colour = q < .05)) +
  geom_point() +
  facet_wrap(~ model, scales = "free_x")
adjustment_plot <- ggplot(comparison, aes(beta_M0, beta_M3, colour = q_M3 < .05)) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0, linetype = 2)

keep <- complete.cases(md[c("BA_resid_z", "sex", adjust)])
sex_results <- do.call(rbind, lapply(c("Female", "Male", "Interaction"), function(g) {
  if (g == "Interaction") {
    z <- metabolite_slopes(keep, c("BA_resid_z * sex", adjust), "BA_resid_z:sexMale")
  } else {
    z <- metabolite_slopes(keep & md[["sex"]] == g, c("BA_resid_z", adjust), "BA_resid_z")
  }
  transform(z, group = g, q = p.adjust(p, "BH"))
}))
paired <- merge(subset(sex_results, group == "Female"), subset(sex_results, group == "Male"),
                by = "metabolite", suffixes = c("_F", "_M"))
concordance <- function(features) {
  d <- paired[paired[["metabolite"]] %in% features, ]
  with(d, data.frame(n = nrow(d), pearson = cor(beta_F, beta_M),
                     fraction_same_direction = mean(sign(beta_F) == sign(beta_M))))
}
m3_concordance <- concordance(m3_hits)
sex_plot <- ggplot(paired, aes(beta_F, beta_M, colour = metabolite %in% m3_hits)) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0, linetype = 2)
interaction_plot <- ggplot(subset(sex_results, group == "Interaction"), aes(beta, -log10(q))) +
  geom_point() +
  geom_hline(yintercept = -log10(.05), linetype = 2)
# After module 08: concordance(names(signature_beta)[-1])
signature_forest <- function(features) {
  d <- subset(sex_results, metabolite %in% features & group != "Interaction")
  ggplot(d, aes(beta, metabolite, colour = group)) +
    geom_errorbar(aes(xmin = lower, xmax = upper), orientation = "y", position = position_dodge(.5)) +
    geom_point(position = position_dodge(.5)) +
    scale_colour_manual(values = c(Female = "#B3523F", Male = "#366795"))
}
