# Biological aging and multi-omics profiling
# Analysis: baseline characteristics and first recorded disease risk
# Corresponding results: Tables S2-S4, Figures S3-S4.
# Participant-level data require authorized access.

# baseline: one row per participant with preprocessed baseline variables.
# risk_sets: a long-format data frame containing disease-specific risk sets.
# years: follow-up time in years; event: disease occurrence (0/1).
# y: ascertainable 730-day disease status (0/1), otherwise NA.
# BA_resid: biological age residual in years.
# Sex: 1 = male, 2 = female.
# Smoking and medication use: binary flags.
# drink_status: 1 = never, 2 = less than monthly, 3 = more than monthly.
library(survival)
library(ggplot2)

# 1. Baseline summaries and omnibus tests. BA residual defines the groups.
baseline_summary <- function(d) {
  groups <- factor(d[["BA_resid_group3"]],
                   levels = c("residual_younger", "residual_concordant", "residual_older"))
  rows <- c(list(Overall = seq_len(nrow(d))), split(seq_len(nrow(d)), groups))
  continuous <- c("age", "BA", "x_age", "BA_resid", "BMI")
  levels_shown <- list(sex = 2, smoke_status = 0:1, drink_status = 1:3,
                       hypertension_new = 1, diabetes_new = 1, stroke = 1)
  tables <- lapply(names(rows), function(group) {
    i <- rows[[group]]
    out <- lapply(continuous, function(key) {
      x <- d[[key]]
      p <- if (key == "BA_resid") NA_real_ else kruskal.test(x, groups)[["p.value"]]
      data.frame(group, N = length(i), variable = key, level = NA_integer_,
                 summary = sprintf("%.2f (%.2f)", mean(x[i], na.rm = TRUE), sd(x[i], na.rm = TRUE)), p)
    })
    for (key in names(levels_shown)) {
      x <- d[[key]]
      n <- as.numeric(table(factor(x[i], levels = levels_shown[[key]])))
      out[[key]] <- data.frame(group, N = length(i), variable = key, level = levels_shown[[key]],
                               summary = sprintf("%d (%.1f%%)", n, 100 * n / sum(!is.na(x[i]))),
                               p = chisq.test(table(x, groups), correct = FALSE)[["p.value"]])
    }
    do.call(rbind, out)
  })
  do.call(rbind, tables)
}
baseline_results <- baseline_summary(baseline)

# 2. Cox models per one-year higher BA residual.
disease <- c(hypertension_new = "Hypertension", diabetes_new = "Diabetes",
             CHD = "Coronary heart disease", stroke = "Stroke",
             liverdisease = "Chronic hepatitis or cirrhosis")
risk <- risk_sets
risk[["sex"]] <- factor(risk[["sex"]], levels = c(2, 1), labels = c("Female", "Male"))
categorical <- c("smoke_status", "drink_status", "HBP_drug", "lipid_drug")
risk[categorical] <- lapply(risk[categorical], factor)
primary <- c("BA_resid", "age", "sex")
models <- primary_sets <- list()

for (k in names(disease)) {
  for (s in c("primary", "extended")) {
    a <- subset(risk, endpoint == k & scenario == "primary")
    terms <- primary
    if (s == "extended") {
      meds <- if (k == "hypertension_new") "lipid_drug" else c("HBP_drug", "lipid_drug")
      terms <- c(primary, "BMI", "smoke_status", "drink_status", meds)
    }
    missing_covariates <- sum(!complete.cases(a[terms]))
    a <- droplevels(a[complete.cases(a[terms]), ])
    if (s == "primary") primary_sets[[k]] <- a
    result <- data.frame(endpoint = k, scenario = s, n = nrow(a), events = sum(a[["event"]]),
                         missing_covariates, person_years = sum(a[["years"]]),
                         HR = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_,
                         ph_p = NA_real_, global_ph_p = NA_real_)
    fit <- coxph(reformulate(terms, "Surv(years, event)"), data = a, ties = "efron", x = TRUE)
    
    cf <- coef(summary(fit))["BA_resid", ]
    result[c("HR", "lower", "upper")] <- as.list(exp(cf[1] + c(0, -1, 1) * qnorm(.975) * cf[3]))
    result[["p"]] <- cf[[5]]
    
    ph <- cox.zph(fit)[["table"]]
    result[c("ph_p", "global_ph_p")] <- as.list(ph[c("BA_resid", "GLOBAL"), "p"])
    models[[paste(k, s)]] <- result
  }
}
cox_results <- do.call(rbind, models)
cox_results[["rate_per_1000"]] <- with(cox_results, 1000 * events / person_years)
main <- cox_results[["scenario"]] == "primary"
cox_results[["q"]] <- NA_real_
cox_results[["q"]][main] <- p.adjust(cox_results[["p"]][main], "BH", n = 5)

# 3. Standardized 2-year risk and pointwise delta-method CIs.
curves <- list()
for (k in names(disease)) {
  a <- subset(primary_sets[[k]], !is.na(y))
  fit <- glm(y ~ BA_resid + age + sex, data = a, family = binomial())
  limits <- quantile(a[["BA_resid"]], c(.025, .975))
  curves[[k]] <- do.call(rbind, lapply(seq(limits[1], limits[2], length.out = 111), function(x) {
    X <- model.matrix(~ BA_resid + age + sex, transform(a, BA_resid = x))
    p <- plogis(drop(X %*% coef(fit)))
    risk_mean <- mean(p)
    gradient <- colMeans(X * (p * (1 - p))) / (risk_mean * (1 - risk_mean))
    se <- sqrt(drop(gradient %*% vcov(fit) %*% gradient))
    ci <- plogis(qlogis(risk_mean) + c(-1, 1) * 1.96 * se)
    data.frame(endpoint = k, BA_resid = x, risk = risk_mean, lower = ci[1], upper = ci[2])
  }))
}
risk_curves <- do.call(rbind, curves)
risk_plot <- ggplot(risk_curves, aes(BA_resid, risk)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "#C5DFE4") +
  geom_line(colour = "#19566B") +
  facet_wrap(~ endpoint, scales = "free_y", labeller = as_labeller(disease)) +
  labs(x = "Baseline BA residual (years)", y = "Adjusted 2-year risk")

# 4. Age-adjusted sex strata and pooled interaction (male-to-female HR ratio).
estimates <- diagnostics <- list()
for (k in names(disease)) {
  a <- primary_sets[[k]]
  for (g in c("Female", "Male", "Interaction")) {
    pooled <- g == "Interaction"
    d <- if (pooled) a else a[a[["sex"]] == g, ]
    formula <- if (pooled) {
      Surv(years, event) ~ BA_resid * sex + age
    } else {
      Surv(years, event) ~ BA_resid + age
    }
    fit <- coxph(formula, d, ties = "efron", x = TRUE)
    term <- if (pooled) "BA_resid:sexMale" else "BA_resid"
    cf <- coef(summary(fit))[term, ]
    estimates[[paste(k, g)]] <- data.frame(endpoint = k, group = g, n = nrow(d), events = sum(d[["event"]]),
      HR = exp(cf[1]), lower = exp(cf[1] - 1.96 * cf[3]), upper = exp(cf[1] + 1.96 * cf[3]), p = cf[5])
    ph <- cox.zph(fit)[["table"]]
    diagnostics[[paste(k, g)]] <- data.frame(endpoint = k, group = g, term = rownames(ph), ph, row.names = NULL)
  }
}
sex_results <- do.call(rbind, estimates)
sex_ph_tests <- do.call(rbind, diagnostics)
interactions <- subset(sex_results, group == "Interaction")
interactions[["q"]] <- p.adjust(interactions[["p"]], "BH", n = 5)
strata <- subset(sex_results, group != "Interaction")
index <- match(strata[["endpoint"]], interactions[["endpoint"]])
strata[["p_interaction"]] <- interactions[["p"]][index]
strata[["q_interaction"]] <- interactions[["q"]][index]
strata[["outcome"]] <- factor(disease[strata[["endpoint"]]], levels = rev(unname(disease)))
sex_plot <- ggplot(strata, aes(HR, outcome, colour = group)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_errorbar(aes(xmin = lower, xmax = upper), orientation = "y", position = position_dodge(.5), width = .15) +
  geom_point(position = position_dodge(.5)) +
  scale_x_log10() +
  scale_colour_manual(values = c(Female = "#B3523F", Male = "#366795")) +
  labs(x = "Age-adjusted HR per year higher BA residual (95% CI)", y = NULL, colour = NULL)
