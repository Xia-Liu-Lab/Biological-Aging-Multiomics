# Biological aging and multi-omics profiling
# Analysis: development and internal evaluation of the metabolite signature.
# Corresponding results: Figures 4A-C, S11-S13 and Tables S14-S16, S24.
# Participant-level data require authorized access.
# metabolites: samples x 848 QC-passing metabolites.
# metadata contains matched participants in the same row order.
# BA_resid is in years; sex: 1 = male, 2 = female.
library(glmnet)
library(ggplot2)
library(dplyr)

covars <- c("BMI", "smoke_status", "drink_status", "lipid_drug", "HBP_drug")
eligible <- complete.cases(metadata[c("BA_resid", "age", "sex", covars)])
d <- metadata[eligible, ]
factors <- c("sex", covars[-1])
d[factors] <- lapply(d[factors], factor)
X <- log2(as.matrix(metabolites[eligible, , drop = FALSE]))
cutoffs <- quantile(d[["BA_resid"]], c(.25, .75))
y <- with(d, ifelse(BA_resid <= cutoffs[1], 0L, ifelse(BA_resid >= cutoffs[2], 1L, NA_integer_)))
strata <- ifelse(is.na(y), "Middle", ifelse(y == 1, "Older", "Younger"))
clinical <- model.matrix(~ age + sex + BMI + smoke_status, d)
sizes <- c(5, 8, 10, 12, 14, 16, 20)
N_final <- 14L

folds <- function(group, order) {
  id <- integer(length(group))
  for (g in order) {
    ix <- which(group == g)
    id[ix] <- sample(rep(1:5, length.out = length(ix)))
  }
  id
}
set.seed(123)
outer <- folds(strata, unique(strata))
set.seed(123)
inner <- lapply(1:5, function(f) folds(y[outer != f & !is.na(y)], 0:1))

rank_features <- function(screen_rows, train, foldid) {
  dat <- d[screen_rows, ]
  p <- apply(X[screen_rows, , drop = FALSE], 2, function(response) {
    fit <- lm(response ~ BA_resid + BMI + smoke_status + drink_status + lipid_drug + HBP_drug, data = dat)
    coef(summary(fit))["BA_resid", 4]
  })
  q <- p.adjust(p, "BH")
  ids <- names(q)[which(q < .05)]
  xt <- X[train, ids, drop = FALSE]
  xt <- xt[, !duplicated(t(xt)) & apply(xt, 2, sd) > 0, drop = FALSE]
  fits <- lapply(c(.25, .50, .75, .90), function(a) {
    cv.glmnet(xt, y[train], family = "binomial", alpha = a, foldid = foldid,
              type.measure = "deviance", standardize = TRUE, nlambda = 100)
  })
  loss <- vapply(fits, function(f) f[["cvm"]][which.min(abs(f[["lambda"]] - f[["lambda.1se"]]))], numeric(1))
  fit <- fits[[which.min(loss)]]
  beta <- as.matrix(coef(fit, s = "lambda.1se"))[-1, 1]
  importance <- abs(beta * apply(xt, 2, sd))
  ranked <- character()
  for (id in names(sort(importance[importance > 0], decreasing = TRUE))) {
    trial <- c(ranked, id)
    design <- cbind(1, xt[, trial, drop = FALSE])
    if (qr(design)[["rank"]] == ncol(design)) ranked <- trial
    if (length(ranked) == max(sizes)) break
  }
  list(fit = fit, candidates = colnames(xt), ranked = ranked, importance = importance, screen_q = q)
}

refit <- function(design, train) {
  glm.fit(design[train, , drop = FALSE], y[train], family = binomial(),
          control = glm.control(maxit = 100))[["coefficients"]]
}
oof <- list()
fold_selection <- list()
set.seed(123)
for (f in 1:5) {
  train <- which(outer != f & !is.na(y))
  test <- which(outer == f & !is.na(y))
  rank_f <- rank_features(which(outer != f), train, inner[[f]])
  fold_selection[[f]] <- data.frame(fold = f, metabolite = colnames(X),
    screen_q = unname(rank_f[["screen_q"]]), rank = match(colnames(X), rank_f[["ranked"]]))
  full <- predict(rank_f[["fit"]], X[test, rank_f[["candidates"]], drop = FALSE],
                  s = "lambda.1se", type = "response")
  base_prob <- plogis(drop(clinical[test, , drop = FALSE] %*% refit(clinical, train)))
  for (n in sizes[sizes <= length(rank_f[["ranked"]])]) {
    xm <- X[, head(rank_f[["ranked"]], n), drop = FALSE]
    met <- cbind(Intercept = 1, xm)
    both <- cbind(clinical, xm)
    oof[[length(oof) + 1L]] <- data.frame(fold = f, size = n, row = test, y = y[test],
      Baseline = base_prob, Full_ENet = drop(full),
      TopN = plogis(drop(met[test, , drop = FALSE] %*% refit(met, train))),
      Combined = plogis(drop(both[test, , drop = FALSE] %*% refit(both, train))))
  }
}
predictions <- bind_rows(oof) %>%
  group_by(size) %>%
  filter(n_distinct(fold) == 5) %>%
  ungroup() %>%
  tidyr::pivot_longer(Baseline:Combined, names_to = "model", values_to = "p")
roc_curve <- function(y, p) pROC::roc(y, p, levels = 0:1, direction = "<", quiet = TRUE)
performance_by_fold <- predictions %>%
  group_by(size, fold, model) %>%
  summarise(AUC = as.numeric(pROC::auc(roc_curve(y, p))), Brier = mean((y - p)^2), .groups = "drop")
performance_by_size <- performance_by_fold %>%
  group_by(size, model) %>%
  summarise(mean_AUC = mean(AUC), sd_AUC = sd(AUC), Brier = mean(Brier), .groups = "drop")

chosen <- subset(predictions, size == N_final)
chosen <- chosen[order(chosen[["row"]]), ]
pooled <- lapply(split(chosen, chosen[["model"]]), function(t) {
  p <- pmin(pmax(t[["p"]], 1e-6), 1 - 1e-6)
  lp <- qlogis(p)
  obs <- t[["y"]]
  roc <- roc_curve(obs, p)
  ci <- as.numeric(pROC::ci.auc(roc, method = "delong"))
  data.frame(AUC = ci[2], lower = ci[1], upper = ci[3], Brier = mean((obs - p)^2),
    intercept = unname(coef(glm(obs ~ offset(lp), family = binomial()))[1]),
    slope = unname(coef(glm(obs ~ lp, family = binomial()))[2]))
})
performance <- bind_rows(pooled, .id = "model")
auc <- setNames(performance[["AUC"]], performance[["model"]])
delta_auc <- c(auc["Combined"] - auc["Baseline"], auc["TopN"] - auc["Full_ENet"])
calibration <- chosen %>%
  group_by(model) %>%
  mutate(decile = ntile(p, 10)) %>%
  group_by(model, decile) %>%
  summarise(predicted = mean(p), observed = mean(y), .groups = "drop")
size_plot <- ggplot(subset(performance_by_size, model %in% c("TopN", "Combined")), aes(size, mean_AUC, colour = model)) +
  geom_line() +
  geom_errorbar(aes(ymin = mean_AUC - sd_AUC, ymax = mean_AUC + sd_AUC))
roc_plot <- pROC::ggroc(lapply(split(chosen, chosen[["model"]]), function(t) roc_curve(t[["y"]], t[["p"]])), legacy.axes = TRUE)
calibration_plot <- ggplot(calibration, aes(predicted, observed, colour = model)) +
  geom_point() +
  geom_line() +
  geom_abline(slope = 1, intercept = 0, linetype = 2)

# Screen on all eligible participants; rank and refit only in the extreme quartiles.
train <- which(!is.na(y))
set.seed(123)
final <- rank_features(seq_len(nrow(d)), train, folds(y[train], 0:1))
top <- head(final[["ranked"]], N_final)
candidate_pool <- data.frame(metabolite = colnames(X), screen_q = unname(final[["screen_q"]]),
                             selected = colnames(X) %in% top)
outer_selection <- bind_rows(fold_selection)
design <- cbind(Intercept = 1, X[, top, drop = FALSE])
signature_beta <- refit(design, train)
signature_score <- drop(design %*% signature_beta)
signature_coef <- data.frame(metabolite = top, coefficient = unname(signature_beta[-1]),
                             importance = unname(final[["importance"]][top]))
score_data <- data.frame(age = d[["age"]], BA_resid = d[["BA_resid"]], signature_score,
  group = cut(d[["BA_resid"]], c(-Inf, cutoffs, Inf), labels = c("Lower", "Middle", "Upper")))
coef_plot <- ggplot(signature_coef, aes(coefficient, reorder(metabolite, coefficient))) +
  geom_col()
residual_plot <- ggplot(subset(score_data, BA_resid > -25 & BA_resid < 40), aes(BA_resid, signature_score)) +
  geom_point(alpha = .15) +
  geom_smooth(method = "loess", formula = y ~ x, span = .9)
age_plot <- ggplot(score_data, aes(age, signature_score, colour = group)) +
  geom_point(alpha = .1) +
  geom_smooth(method = "loess", formula = y ~ x, span = .9)

# Table S24 uses the actual extreme-quartile classifier rows.
by_group <- split(train, factor(y[train], levels = 0:1, labels = c("Lower", "Upper")))
modeling_n <- lengths(by_group)
baseline_continuous <- bind_rows(lapply(c("BA_resid", "age", "BMI"), function(key) {
  values <- lapply(by_group, function(i) d[[key]][i])
  mu <- vapply(values, mean, numeric(1))
  sigma <- vapply(values, sd, numeric(1))
  p <- if (key == "BA_resid") NA_real_ else kruskal.test(values)[["p.value"]]
  data.frame(variable = key, lower_mean = mu[1], lower_sd = sigma[1], upper_mean = mu[2],
             upper_sd = sigma[2], p, SMD = abs(diff(mu)) / sqrt(mean(sigma^2)), row.names = NULL)
}))
baseline_categorical <- bind_rows(lapply(factors, function(key) {
  tab <- table(d[[key]][train], y[train])
  proportions <- prop.table(tab, 2)
  a <- proportions[-1, 1]
  b <- proportions[-1, 2]
  covariance <- function(v) diag(as.numeric(v), nrow = length(v)) - tcrossprod(v)
  pooled_cov <- (covariance(a) + covariance(b)) / 2
  smd <- sqrt(drop(crossprod(a - b, solve(pooled_cov, a - b))))
  data.frame(variable = key, level = rownames(tab), lower_n = tab[, 1], lower_pct = 100 * proportions[, 1],
             upper_n = tab[, 2], upper_pct = 100 * proportions[, 2],
             p = chisq.test(tab, correct = FALSE)[["p.value"]], SMD = smd, row.names = NULL)
}))
female_difference_pp <- with(subset(baseline_categorical, variable == "sex" & level == "2"),
                             abs(upper_pct - lower_pct))
