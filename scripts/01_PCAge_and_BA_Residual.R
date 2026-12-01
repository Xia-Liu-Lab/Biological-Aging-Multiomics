# Biological aging and multi-omics profiling
# Analysis: principal component analysis and application of the Chinese PCAge model
# Corresponding results: PCAge inputs (Supplementary Table 1) and the BA
# measure used to derive the residual (Supplementary Figure 2).
# Participant-level data and fitted models require authorized access.
library(survival)

# 1. PCA of the final preprocessed inputs.
# Rows are keyed by participant ID; columns follow the original PCA input order.
pcage_components <- function(x) {
  pca <- prcomp(scale(x), center = FALSE, scale. = FALSE)
  pca[["x"]][, 1:19, drop = FALSE]
}

# 2. Apply the existing sex-specific Chinese PCAge models.
# metadata contains ID, age (years) and sex (1 = male, 2 = female).
apply_pcage_model <- function(pcs, metadata, model_file) {
  models <- new.env()
  load(model_file, envir = models)
  ids <- as.character(metadata[["ID"]])
  age <- metadata[["age"]]
  sex <- as.character(metadata[["sex"]])
  predictors <- data.frame(age = age, pcs[ids, , drop = FALSE])
  delta <- rep(NA_real_, length(ids))

  for (group in c("M", "F")) {
    rows <- if (group == "M") which(sex == "1") else which(sex == "2")
    if (!length(rows)) next
    full <- models[[paste0("coxModel", group)]]
    null <- models[[paste0("nullModel", group)]]
    newdata <- predictors[rows, , drop = FALSE]
    full_risk <- predict(full, newdata = newdata, type = "risk")
    age_risk <- predict(null, newdata = newdata, type = "risk")
    doubling_time <- round(log(2) / coef(full)[["age"]], 2)
    delta[rows] <- log(full_risk / age_risk) / log(2) * doubling_time
  }
  data.frame(ID = ids, age = age, x_age = delta, BA = age + delta)
}

# Example usage (requires authorized input data and model files)
# pcs <- pcage_components(pca_inputs)
# scores <- apply_pcage_model(pcs, metadata, file.path(model_dir, "BioAgeModel.Rda"))