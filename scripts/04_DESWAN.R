# Biological aging and multi-omics profiling
# Analysis: cross-sectional DE-SWAN contrasts and participant bootstrap.
# Corresponding results: Figures 1G-H and S5.
# Participant-level data require authorized access.
# sgb: samples x SGBs, untransformed relative abundance.
# metadata rows match sgb. Age is in years.
# BMI, smoke_status and drink_status use the original numeric coding.
# BA_resid_z and BA_resid_group3 are full-cohort variables.

library(ggplot2)
library(mgcv)

Y <- as.matrix(sgb[, colMeans(sgb > 0) > .10, drop = FALSE])
age <- metadata[["age"]]
centers <- seq(35, 89, by = 2)
groups <- split(seq_along(age), factor(metadata[["BA_resid_group3"]],
  levels = c("residual_younger", "residual_concordant", "residual_older"),
  labels = c("Lower", "Middle", "Upper")))
formula_full <- ~ BMI + smoke_status + drink_status + BA_resid_z
X <- model.matrix(formula_full, model.frame(formula_full, metadata, na.action = na.pass))

# Partial age-half contrast for each SGB, using the DE-SWAN one-df chi-square test.
window_counts <- function(ids, group) {
  covars <- X
  if (group != "Full") covars <- X[, colnames(X) != "BA_resid_z", drop = FALSE]
  ids <- ids[complete.cases(covars[ids, , drop = FALSE], age[ids])]
  do.call(rbind, lapply(centers, function(t) {
    i <- ids[abs(age[ids] - t) <= 10 & age[ids] != t]
    side <- as.integer(age[i] > t)
    p <- rep(NA_real_, ncol(Y))
    if (any(side == 0) && any(side == 1)) {
      base <- covars[i, , drop = FALSE]
      u <- qr.resid(qr(base), side)
      fit <- qr(cbind(base, side))
      df <- length(i) - fit[["rank"]]
      if (sum(u^2) > 1e-10 && df > 0) {
        y <- Y[i, , drop = FALSE]
        ss <- colSums(y^2)
        Q <- qr.Q(fit)[, seq_len(fit[["rank"]]), drop = FALSE]
        rss <- ss - colSums(crossprod(Q, y)^2)
        rss[rss <= ss * 1e-12] <- NA_real_
        statistic <- drop(crossprod(u, y))^2 / sum(u^2) / (rss / df)
        p <- pchisq(statistic, df = 1, lower.tail = FALSE)
      }
    }
    data.frame(group, center = t, left = sum(side == 0), right = sum(side == 1),
               tested = sum(is.finite(p)), count = sum(p < .05, na.rm = TRUE))
  }))
}

run_windows <- function(b) {
  ids <- groups
  if (b > 0) {
    set.seed(261127L + b)
    ids <- lapply(groups, function(i) sample(i, length(i), replace = TRUE))
  }
  ids[["Full"]] <- unlist(ids, use.names = FALSE)
  do.call(rbind, lapply(names(ids), function(g) window_counts(ids[[g]], g)))
}

observed <- run_windows(0)
smooth_counts <- function(d) {
  fit <- gam(count ~ s(center, bs = "cs"), data = d)
  grid <- data.frame(center = seq(min(d[["center"]]), max(d[["center"]]), by = .1))
  transform(grid, group = d[["group"]][1], count = as.numeric(predict(fit, grid)))
}
curves <- do.call(rbind, lapply(split(observed, observed[["group"]]), smooth_counts))
smooth_peaks <- do.call(rbind, lapply(split(curves, curves[["group"]]), function(d) d[which.max(d[["count"]]), ]))
age_plot <- ggplot(curves, aes(center, count)) +
  geom_line() +
  geom_point(data = smooth_peaks) +
  facet_wrap(~ group) +
  labs(x = "Window center (years)", y = "SGBs with nominal P < 0.05")

# Bootstrap maxima use raw counts. Flat profiles have no identifiable peak.
mark_peaks <- function(d) {
  ok <- d[["tested"]] > 0
  counts <- d[["count"]][ok]
  peak <- rep(FALSE, nrow(d))
  if (length(unique(counts)) > 1) peak <- ok & d[["count"]] == max(counts)
  transform(d, included = as.integer(peak), unique_peak = as.integer(peak & sum(peak) == 1))
}
mark_groups <- function(d) do.call(rbind, lapply(split(d, d[["group"]]), mark_peaks))
observed_peaks <- subset(mark_groups(observed), included == 1)
bootstrap <- do.call(rbind, lapply(seq_len(1000), function(b) mark_groups(run_windows(b))))
frequency <- aggregate(cbind(included, unique_peak) ~ group + center, bootstrap, sum)
peak_plot <- ggplot(frequency, aes(center)) +
  geom_col(aes(y = included), fill = "#ADC6CE") +
  geom_col(aes(y = unique_peak), fill = "#316477") +
  geom_vline(data = observed_peaks, aes(xintercept = center), linetype = 2) +
  facet_wrap(~ group) +
  labs(x = "Window center (years)", y = "Bootstrap replicates")
