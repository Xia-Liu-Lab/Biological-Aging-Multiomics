# Biological aging and multi-omics profiling
# Analysis: associations between plasma metabolites and selected SGBs.
# Corresponding results: Figures 3F, 4D and Tables S13, S17.
# Participant-level data require authorized access.
# metadata, metabolites and sgb contain matched participants in the same row order.
# SGB relative abundances are expressed in percent.
# selected: M4 SGB hits from script 05.
# m3_hits: significant metabolites from script 07.
# signature_beta and signature_score: outputs from script 08.
library(dplyr)
library(ggplot2)
controls <- c("log_depth", "BMI", "smoke_status", "drink_status", "lipid_drug", "HBP_drug")
keep <- complete.cases(metadata[controls])
d <- metadata[keep, controls, drop = FALSE]
d[controls[3:6]] <- lapply(d[controls[3:6]], factor)
ids <- sort(unique(selected[["feature"]]))
S <- as.matrix(sgb[keep, ids, drop = FALSE])
L <- log2(as.matrix(metabolites[keep, , drop = FALSE]))
Z <- scale(L[, m3_hits, drop = FALSE])

# Detection in all paired participants; abundance among carriers.
pair_models <- function(s, m) {
  a <- d
  a[["met_z"]] <- Z[, m]
  a[["abundance"]] <- S[, s]
  a[["present"]] <- as.integer(a[["abundance"]] > 0)
  terms <- c("met_z", controls)
  binary <- glm(reformulate(terms, "present"), data = a, family = binomial())
  carriers <- subset(a, present == 1)
  fits <- list(prevalence = binary)
  if (nrow(carriers) >= 20) {
    fits[["abundance"]] <- lm(reformulate(terms, "log(abundance)"), data = carriers, singular.ok = FALSE)
  }
  bind_rows(lapply(names(fits), function(part) {
    fit <- fits[[part]]
    cf <- coef(summary(fit))["met_z", ]
    critical <- if (part == "prevalence") qnorm(.975) else qt(.975, df.residual(fit))
    data.frame(SGB = s, metabolite = m, part, n = nobs(fit), beta = cf[1], se = cf[2],
               lower = cf[1] - critical * cf[2], upper = cf[1] + critical * cf[2], p = cf[4])
  }))
}
pairs <- expand.grid(s = ids, m = m3_hits, stringsAsFactors = FALSE)
associations <- bind_rows(Map(pair_models, pairs[["s"]], pairs[["m"]]))
associations[["q"]] <- p.adjust(associations[["p"]], "BH")
counts <- associations %>%
  group_by(SGB, part) %>%
  summarise(positive = sum(q < .05 & beta > 0), negative = sum(q < .05 & beta < 0), .groups = "drop")
count_plot <- ggplot(tidyr::pivot_longer(counts, c(positive, negative)), aes(SGB, value, fill = name)) +
  geom_col(position = "dodge") +
  facet_wrap(~ part)

# Partial Spearman correlations; calculate all ranks within the relevant sample.
exposures <- cbind(L[, names(signature_beta)[-1], drop = FALSE], Signature_score = signature_score[rownames(d)])
partial <- function(s, part) {
  use <- rep(TRUE, nrow(d))
  if (part == "abundance") use <- S[, s] > 0
  a <- d[use, , drop = FALSE]
  a[["log_depth"]] <- rank(a[["log_depth"]])
  a[["BMI"]] <- rank(a[["BMI"]])
  design <- qr(model.matrix(~ ., a))
  response <- if (part == "prevalence") as.integer(S[use, s] > 0) else S[use, s]
  X <- apply(exposures[use, , drop = FALSE], 2, rank)
  rho <- drop(cor(qr.resid(design, rank(response)), qr.resid(design, X)))
  df <- nrow(a) - design[["rank"]] - 1L
  data.frame(SGB = s, part, feature = colnames(X), n = nrow(a), rho,
             p = 2 * pt(-abs(rho) * sqrt(df / (1 - rho^2)), df))
}
grid <- expand.grid(s = ids, part = c("prevalence", "abundance"), stringsAsFactors = FALSE)
correlations <- bind_rows(Map(partial, grid[["s"]], grid[["part"]]))
correlations[["q"]] <- p.adjust(correlations[["p"]], "BH")
cor_plot <- ggplot(correlations, aes(SGB, feature, fill = rho)) +
  geom_tile() +
  geom_text(aes(label = ifelse(q < .05, "**", ifelse(q < .20, "*", "")))) +
  scale_fill_gradient2() +
  facet_wrap(~ part)
