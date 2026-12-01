# Biological aging and multi-omics profiling
# Analysis: clinical indicators and composite burden scores.
# Corresponding results: Figures 5, S15 and Tables S18-S20.
# Participant-level data require authorized access.
# clinical_ref: clinical reference population with participant row names.
# *_z columns are standardized after 1st/99th percentile winsorization.
# Insulin, HOMA-IR, Lp(a) and CRP are log-transformed before standardization.
# APOA_z retains its measured direction; B_GLU is in mmol/L.
# metadata and metabolites contain matched signature-cohort participants.
# signature_beta and signature_score are outputs from module 08.
# sex: 1 = male, 2 = female.
library(ggplot2)
library(dplyr)

components <- list(Gly_IR_module = c("B_GLU_z", "insulin_z", "HOMA_IR_z", "HBA1c_z"),
  Athero_module = c("ApoB_z", "APOA_z", "Apo_ratio_z", "LPA_z"),
  Vascular_module = c("max_baPWV_z", "SBP_z"),
  Inflammaging_module = c("CRP_z", "WBC_z", "PLT_z"))
clinical <- clinical_ref
for (domain in names(components)) {
  items <- clinical_ref[components[[domain]]]
  if (domain == "Athero_module") items[["APOA_z"]] <- -items[["APOA_z"]]
  clinical[[domain]] <- as.numeric(scale(rowMeans(items, na.rm = TRUE)))
}
outcomes <- c("B_GLU", "insulin_z", "HOMA_IR_z", "HBA1c_z", "Gly_IR_module",
  "ApoB_z", "APOA_z", "Apo_ratio_z", "LPA_z", "Athero_module",
  "max_baPWV_z", "SBP_z", "Vascular_module", "CRP_z", "WBC_z", "PLT_z", "Inflammaging_module")
clinical <- clinical[rownames(metadata), outcomes, drop = FALSE]
controls <- c("age", "sex", "BMI", "smoke_status", "drink_status", "lipid_drug", "HBP_drug")
models <- list(M1 = controls[1:2], M2 = controls[1:3], M3 = controls[1:5], M4 = controls)
md <- metadata[controls]
md[["sex"]] <- factor(md[["sex"]], levels = c(2, 1), labels = c("Female", "Male"))
md[controls[4:7]] <- lapply(md[controls[4:7]], factor)
features <- names(signature_beta)[-1]
X <- scale(cbind(Signature = signature_score, log2(as.matrix(metabolites[, features, drop = FALSE]))))

hc3 <- function(d, predictors, term) {
  fit <- lm(reformulate(predictors, "y"), data = d)
  beta <- coef(fit)[[term]]
  se <- NA_real_
  if (all(1 - hatvalues(fit) >= 1e-9)) se <- sqrt(sandwich::vcovHC(fit, type = "HC3")[term, term])
  df <- df.residual(fit)
  half <- qt(.975, df) * se
  data.frame(n = nobs(fit), beta, se, lower = beta - half, upper = beta + half, p = 2 * pt(-abs(beta / se), df))
}
rows <- strata <- list()
for (key in outcomes) {
  keep <- complete.cases(md) & is.finite(clinical[[key]])
  d <- droplevels(md[keep, ])
  d[["y"]] <- clinical[[key]][keep]
  for (id in colnames(X)) {
    d[["x"]] <- X[keep, id]
    for (m in names(models)) {
      r <- hc3(d, c("x", models[[m]]), "x")
      rows[[length(rows) + 1L]] <- data.frame(outcome = key, predictor = id, model = m,
                                              beta_std = r[["beta"]] / sd(d[["y"]]), r)
    }
    if (id == "Signature") {
      covars <- setdiff(controls, "sex")
      for (g in c("Female", "Male", "Interaction")) {
        if (g == "Interaction") {
          r <- hc3(d, c("x * sex", covars), "x:sexMale")
        } else {
          r <- hc3(droplevels(subset(d, sex == g)), c("x", covars), "x")
        }
        strata[[length(strata) + 1L]] <- data.frame(outcome = key, group = g, r)
      }
    }
  }
}
results <- bind_rows(rows) %>%
  group_by(model, signature = predictor == "Signature") %>%
  mutate(q = p.adjust(p, "BH")) %>%
  ungroup()
sex_results <- bind_rows(strata) %>%
  group_by(group) %>%
  mutate(q = p.adjust(p, "BH")) %>%
  ungroup()
nonoverlap <- subset(results, signature & model == "M4" &
                       outcome %in% c("insulin_z", "Athero_module", "max_baPWV_z", "CRP_z"))
forest <- ggplot(subset(results, signature), aes(beta, outcome)) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_errorbar(aes(xmin = lower, xmax = upper), orientation = "y") +
  geom_point() +
  facet_wrap(~ model)
heatmap <- ggplot(subset(results, !signature & model == "M4"), aes(outcome, predictor, fill = beta_std)) +
  geom_tile() +
  scale_fill_gradient2()
burdens <- subset(results, !signature & outcome %in% names(components))
stability <- merge(subset(burdens, model == "M1"), subset(burdens, model == "M4"),
                   by = c("outcome", "predictor"), suffixes = c("_M1", "_M4"))
stability_plot <- ggplot(stability, aes(beta_M1, beta_M4, colour = interaction(q_M1 < .05, q_M4 < .05))) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0, linetype = 2)
sex_plot <- ggplot(subset(sex_results, group != "Interaction"), aes(beta, outcome, colour = group)) +
  geom_errorbar(aes(xmin = lower, xmax = upper), orientation = "y", position = position_dodge(.5), na.rm = TRUE) +
  geom_point(position = position_dodge(.5)) +
  scale_colour_manual(values = c(Female = "#B3523F", Male = "#366795"))
