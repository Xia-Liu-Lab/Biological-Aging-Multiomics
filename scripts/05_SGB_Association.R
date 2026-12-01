# Biological aging and multi-omics profiling
# Analysis: SGB detection and conditional abundance.
# Corresponding results: Figure 2, Figure S6 and Tables S5-S6.
# Participant-level data require authorized access.
# sgb: samples x SGBs, relative abundance in percent.
# metadata has matching participant row names.
# BA_resid is in years; BA_resid_z is standardized in the full cohort.
# sex: 1 = male, 2 = female.
# annotation contains SGB and genus columns.
library(maaslin3)
library(ggplot2)

x <- as.data.frame(sgb[, colMeans(sgb > 0) > .10, drop = FALSE]) / 100
md <- metadata
factors <- c("smoke_status", "drink_status", "lipid_drug", "HBP_drug")
md[factors] <- lapply(md[factors], factor)
controls <- c("log_depth", "BMI", factors)
models <- list(M0 = character(), M1 = controls[1], M2 = controls[1:2],
               M3 = controls[1:4], M4 = controls)

# MaAsLin3 1.5.8 requires a working directory. Return only coefficient summaries.
component_fit <- function(d, terms, target, seed, median_test = TRUE, native_eligible = FALSE) {
  d <- droplevels(d[complete.cases(d[terms]), terms, drop = FALSE])
  scratch <- tempfile()
  on.exit(unlink(scratch, recursive = TRUE))
  set.seed(seed)
  fit <- maaslin3::maaslin3(input_data = x[rownames(d), , drop = FALSE], input_metadata = d,
    output = scratch, formula = paste("~", paste(terms, collapse = " + ")),
    normalization = "NONE", transform = "LOG", standardize = FALSE,
    min_abundance = 0, min_prevalence = 0, zero_threshold = 0, augment = TRUE,
    median_comparison_abundance = median_test, median_comparison_prevalence = FALSE,
    subtract_median = FALSE, correction = "BH", max_significance = .20, cores = 1,
    save_models = FALSE, plot_summary_plot = FALSE, plot_associations = FALSE)
  parts <- lapply(c("prevalence", "abundance"), function(part) {
    z <- as.data.frame(fit[[paste0("fit_data_", part)]][["results"]])
    z <- z[which(z[["metadata"]] == target), ]
    ok <- is.finite(z[["pval_individual"]])
    if (native_eligible) ok <- ok & is.finite(z[["qval_individual"]])
    z[["q"]] <- NA_real_
    z[["q"]][ok] <- p.adjust(z[["pval_individual"]][ok], "BH")
    transform(z, component = part, lower = coef - qnorm(.975) * stderr,
              upper = coef + qnorm(.975) * stderr)
  })
  do.call(rbind, parts)
}

screen <- do.call(rbind, lapply(seq_along(models), function(j) {
  z <- component_fit(md, c("BA_resid", models[[j]]), "BA_resid", 731L + j, native_eligible = TRUE)
  transform(z, adjustment = names(models)[j])
}))
hits <- subset(screen, q < .20)
selected <- subset(hits, adjustment == "M4")
heat <- subset(screen, feature %in% hits[["feature"]])
heat[["genus"]] <- annotation[["genus"]][match(heat[["feature"]], annotation[["SGB"]])]
heat[["stars"]] <- with(heat, ifelse(pval_individual < .001, "***",
                              ifelse(pval_individual < .01, "**", ifelse(pval_individual < .05, "*", ""))))
heatmap <- ggplot(heat, aes(adjustment, feature, fill = coef)) +
  geom_tile() +
  geom_text(aes(label = stars)) +
  facet_grid(genus ~ component, scales = "free_y", space = "free_y") +
  scale_fill_gradient2() +
  labs(x = NULL, y = NULL, fill = "Slope")

# M4-adjusted curves averaged over the observed covariate distribution.
adjusted_curve <- function(feature, component) {
  form <- reformulate(c("BA_resid", controls), "y")
  d <- md[c("BA_resid", controls)]
  d[["y"]] <- x[rownames(d), feature]
  d <- d[complete.cases(d), ]
  binary <- component == "prevalence"
  if (binary) {
    d[["y"]] <- as.integer(d[["y"]] > 0)
    n <- nrow(d)
    k <- ncol(model.matrix(form, d)) - 1L
    augmented <- rbind(d, transform(d, y = 1), transform(d, y = 0))
    augmented[["w"]] <- c(rep(1, n), rep(k / (2 * n), 2 * n))
    fit <- glm(form, data = augmented, weights = w, family = binomial())
  } else {
    d <- subset(d, y > 0)
    d[["y"]] <- log2(d[["y"]])
    fit <- lm(form, data = d)
  }
  design <- model.matrix(form, d)
  grid <- seq(min(d[["BA_resid"]]), max(d[["BA_resid"]]), length.out = 161)
  curve <- do.call(rbind, lapply(grid, function(v) {
    design[, "BA_resid"] <- v
    eta <- drop(design %*% coef(fit))
    if (binary) {
      p <- plogis(eta)
      mu <- mean(p)
      g <- colMeans(design * (p * (1 - p))) / (mu * (1 - mu))
      ci <- plogis(qlogis(mu) + c(-1, 1) * qnorm(.975) * sqrt(drop(g %*% vcov(fit) %*% g)))
    } else {
      mu <- mean(eta)
      g <- colMeans(design)
      ci <- mu + c(-1, 1) * qt(.975, df.residual(fit)) * sqrt(drop(g %*% vcov(fit) %*% g))
    }
    data.frame(BA_resid = v, mean = mu, lower = ci[1], upper = ci[2])
  }))
  plot <- ggplot(curve, aes(BA_resid, mean))
  if (!binary) plot <- plot + geom_point(data = d, aes(BA_resid, y), alpha = .25)
  plot +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = .2) +
    geom_line() +
    labs(title = feature, x = "BA residual (years)",
         y = if (binary) "Detection probability" else "Carrier log2 relative abundance")
}
curve_plots <- Map(adjusted_curve, selected[["feature"]], selected[["component"]])

# Sex-specific and interaction slopes per SD. The interaction is male minus female.
md[["sex"]] <- factor(md[["sex"]], levels = c(2, 1), labels = c("Female", "Male"))
md[["male_z"]] <- md[["BA_resid_z"]] * (md[["sex"]] == "Male")
terms <- c("BA_resid_z", controls)
stratified <- do.call(rbind, lapply(levels(md[["sex"]]), function(g) {
  transform(component_fit(subset(md, sex == g), terms, "BA_resid_z", 736L), group = g)
}))
interaction_terms <- c(terms, "sex", "male_z")
interaction <- component_fit(md, interaction_terms, "male_z", 736L)
zero <- component_fit(md, interaction_terms, "male_z", 736L, median_test = FALSE)
zero <- data.frame(zero[c("feature", "component")], p_zero = zero[["pval_individual"]], q_zero = zero[["q"]])
interaction <- merge(interaction, zero, by = c("feature", "component"))
core_sex <- merge(subset(stratified, feature %in% selected[["feature"]]),
                  interaction[c("feature", "component", "p_zero", "q_zero")], by = c("feature", "component"))
sex_plots <- lapply(c("prevalence", "abundance"), function(part) {
  d <- subset(core_sex, component == part)
  if (part == "prevalence") d[c("coef", "lower", "upper")] <- exp(d[c("coef", "lower", "upper")])
  ggplot(d, aes(coef, feature, colour = group)) +
    geom_vline(xintercept = as.integer(part == "prevalence"), linetype = 2) +
    geom_errorbar(aes(xmin = lower, xmax = upper), orientation = "y", position = position_dodge(.5)) +
    geom_point(position = position_dodge(.5)) +
    scale_colour_manual(values = c(Female = "#B3523F", Male = "#366795")) +
    labs(x = if (part == "prevalence") "Odds ratio per SD" else "Carrier log2 abundance slope per SD", y = NULL)
})
