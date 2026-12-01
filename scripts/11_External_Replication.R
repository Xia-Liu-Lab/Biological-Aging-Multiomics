# Partial validation in MTBLS1991 (Fig. 6; Tables S21-S23).
# external_intensity: positive assay intensities, rows aligned to external_metadata.
# Feature keys refer to frozen MAF rows. signature_coef is the SCC coefficient
# table from module 08. rapid_ager and diabetes use 0/1; sex is categorical.
library(ggplot2)

# Curated correspondences; unresolved stereochemistry is retained at parent level.
map <- data.frame(
  target=c("N-Acetyl-L-methionine","Cyclo(Pro-Phe)","N-lactoyl-phenylalanine","N-acetyl-D-Lactosamine",
           "N-Acetylglucosamine 1-Phosphate","L-Cystine","3-O-Methyldopa","Mesaconic acid",
           "3'-Adenylic acid","5,6-Dihydro-5-Methyluracil","Leu-Leu","Kojibiose","2-Furoylglycine","Heptethylene-glycol"),
  candidate=c("N-acetylmethionine",NA,"1-carboxyethylphenylalanine",NA,"N-acetylglucosamine/N-acetylgalactosamine",
              "cystine","3-methoxytyrosine","citraconate/glutaconate","AMP","5,6-dihydrothymine",
              NA,NA,"N-(2-furoyl)glycine",NA),
  evidence=c("CAS, HMDB and formula agree. CID differs. Parent annotation, chiral resolution unverified.",
    "No supported cyclic Pro-Phe annotation.",
    "Historical platform reassignment (doi:10.1038/s41467-024-51174-3). This MAF feature lacks corroborating structure identifiers.",
    "No supported LacNAc linkage annotation.","Candidate lacks the phosphate group.",
    "CAS, CID and HMDB agree. MAF InChI lacks stereochemistry. Cystine disulfide selected.",
    "CAS and formula agree. CID and stereochemical specificity differ. Parent annotation.",
    "Candidate represents other isomers.","MAF AMP is 5-prime. The SCC target is 3-prime.",
    "CAS, CID, HMDB and formula agree. Stereochemistry unspecified.","No verified Leu-Leu assignment.",
    "No verified kojibiose linkage.","CAS, CID, HMDB and formula agree.","No verified matching PEG chain length."))
accepted <- c("N-Acetyl-L-methionine" = "met_0756", "N-lactoyl-phenylalanine" = "met_0046",
              "L-Cystine" = "met_0424", "3-O-Methyldopa" = "met_0215",
              "5,6-Dihydro-5-Methyluracil" = "met_0259", "2-Furoylglycine" = "met_0711")
map[["feature"]] <- unname(accepted[map[["target"]]])
map[["status"]] <- ifelse(is.na(map[["feature"]]), "Excluded",
  ifelse(map[["target"]] == "N-lactoyl-phenylalanine", "Putative reassignment", "Annotation-supported"))
beta <- setNames(signature_coef[["coefficient"]], signature_coef[["metabolite"]])
V <- as.matrix(external_intensity[, unname(accepted), drop = FALSE])
colnames(V) <- names(accepted)
pseudocount <- apply(V, 2, min) / 2
L <- log2(sweep(V, 2, pseudocount, "+"))
Z <- scale(L)
directions <- sign(beta[colnames(Z)])
component_scaling <- data.frame(target = colnames(Z), pseudocount, mean_log2 = colMeans(L),
                                sd_log2 = apply(L, 2, sd), direction = directions)
score <- as.numeric(scale(rowMeans(sweep(Z, 2, directions, "*"))))
d <- external_metadata
group <- factor(d[["rapid_ager"]], 0:1, c("Healthy agers", "Rapid agers"))
group_test <- wilcox.test(score ~ group, alternative = "two.sided")
group_summary <- do.call(rbind, lapply(split(score, group), function(x) {
  data.frame(n = length(x), available = sum(is.finite(x)), mean = mean(x), median = median(x),
             q25 = unname(quantile(x, .25)), q75 = unname(quantile(x, .75)))
}))
group_plot <- ggplot(data.frame(group, score), aes(group, score, fill = group)) +
  geom_boxplot(outlier.shape = NA)

# Penalized likelihood-ratio inference for the Firth logistic slope.
firth_profile <- function(model) {
  X <- model.matrix(model); y <- model$y; b <- coef(model); j <- match("x", names(b))
  loss <- function(par) {
    eta <- drop(X %*% par)
    w <- plogis(eta)*plogis(-eta)
    ch <- tryCatch(chol(crossprod(X*sqrt(w))),error=function(e) NULL)
    if (is.null(ch)) return(1e100)
    sum(pmax(eta,0) - y*eta + log1p(exp(-abs(eta)))) - sum(log(diag(ch)))
  }
  best <- loss(b)
  dev <- function(value) {
    constrained <- function(other) {
      par <- b; par[j] <- value; par[-j] <- other; loss(par)
    }
    opt <- optim(b[-j],constrained,method="BFGS",control=list(reltol=1e-12,maxit=600))

    2*(opt$value-best)
  }

  cutoff <- qchisq(.95,1)
  bound <- function(side) {
    step <- .5
    while(dev(b[j]+side*step)<cutoff && step<64) step <- 2*step
    uniroot(function(v) dev(v)-cutoff,sort(c(b[j],b[j]+side*step)),tol=1e-7)$root
  }
  c(lower=bound(-1),upper=bound(1),p=pchisq(max(0,dev(0)),1,lower.tail=FALSE))
}
keys <- c("gait_speed", "total_sppb_score", "moca_total", "sf36_physical_function_index",
          "sf36_mental_health_index", "sf36_general_health_perceptions", "fried_frail_scale", "comorbidity_score")
baseline_numeric <- do.call(rbind, lapply(c("age_years", "bmi", keys), function(k) {
  do.call(rbind, lapply(levels(group), function(g) {
    v <- na.omit(d[[k]][group == g])
    data.frame(group = g, variable = k, n = length(v), mean = mean(v), sd = sd(v), min = min(v), max = max(v))
  }))
}))
baseline_counts <- lapply(d[c("sex", "diabetes")], function(v) table(group, v))

external_fit <- function(k, exposure, name) {
  a <- data.frame(y = d[[k]], x = exposure, age = d[["age_years"]], sex = factor(d[["sex"]]), BMI = d[["bmi"]])
  if (k == "moca_total") a[["y"]][a[["y"]] < 0 | a[["y"]] > 30] <- NA
  a <- na.omit(a)
  form <- y ~ x + age + sex + BMI
  curve <- NULL
  if (k == "diabetes") {
    type <- "Diabetes"
    a[["age"]] <- as.numeric(scale(a[["age"]]))
    a[["BMI"]] <- as.numeric(scale(a[["BMI"]]))
    fit <- glm(form, data = a, family = binomial(), method = brglm2::brglmFit, type = "AS_mean")
    b <- coef(fit)[["x"]]
    profile <- firth_profile(fit)
    ci <- unname(profile[1:2])
    p <- unname(profile[3])
    if (name == "Signature") {
      X <- model.matrix(fit)
      curve <- do.call(rbind, lapply(seq(min(a[["x"]]), max(a[["x"]]), length.out = 151), function(v) {
        X[, "x"] <- v
        risk <- plogis(drop(X %*% coef(fit)))
        mu <- mean(risk)
        g <- colMeans(X * (risk * (1 - risk))) / (mu * (1 - mu))
        half <- qnorm(.975) * sqrt(drop(g %*% vcov(fit) %*% g))
        data.frame(score = v, risk = mu, lo = plogis(qlogis(mu) - half), hi = plogis(qlogis(mu) + half))
      }))
    }
  } else {
    if (k == "fried_frail_scale") {
      type <- "Frailty"
      a[["y"]] <- ordered(a[["y"]])
      fit <- ordinal::clm(form, data = a)
      se <- sqrt(vcov(fit)["x", "x"])
      df <- Inf
    } else if (k == "comorbidity_score") {
      type <- "Count"
      fit <- glm(form, data = a, family = poisson())
      se <- sqrt(sandwich::vcovHC(fit, type = "HC3")["x", "x"])
      df <- Inf
    } else {
      type <- "Function"
      a[["y"]] <- -as.numeric(scale(a[["y"]]))
      fit <- lm(form, data = a)
      se <- sqrt(sandwich::vcovHC(fit, type = "HC3")["x", "x"])
      df <- df.residual(fit)
    }
    b <- coef(fit)[["x"]]
    ci <- b + c(-1, 1) * qt(.975, df) * se
    p <- 2 * pt(-abs(b / se), df)
  }
  reported <- c(b, ci)
  if (type != "Function") reported <- exp(reported)
  list(result = data.frame(endpoint = k, exposure = name, type, n = nrow(a), beta = b,
    beta_low = ci[1], beta_high = ci[2], estimate = reported[1], lower = reported[2], upper = reported[3], p),
    curve = curve)
}

exposures <- cbind(Signature = score, Z)
rows <- list()
for (id in colnames(exposures)) {
  for (k in c(keys, "diabetes")) {
    fit <- external_fit(k, exposures[, id], id)
    rows[[length(rows) + 1L]] <- fit[["result"]]
    if (id == "Signature" && k == "diabetes") diabetes_curve <- fit[["curve"]]
  }
}
external_results <- do.call(rbind, rows)
diabetes_plot <- ggplot(diabetes_curve, aes(score, risk)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = .2) +
  geom_line()
forest <- ggplot(subset(external_results, exposure == "Signature" & endpoint != "diabetes"),
                 aes(beta, endpoint, fill = p < .05)) +
  geom_errorbar(aes(xmin = beta_low, xmax = beta_high), orientation = "y") +
  geom_point(shape = 21) +
  geom_vline(xintercept = 0, linetype = 2)
components <- subset(external_results, exposure != "Signature")
components[["relative_effect"]] <- with(components, ave(beta, type, FUN = function(v) v / max(abs(v))))
heatmap <- ggplot(components, aes(endpoint, exposure, fill = relative_effect)) +
  geom_tile() +
  geom_text(aes(label = ifelse(p < .05, "*", ""))) +
  scale_fill_gradient2(limits = c(-1, 1))
