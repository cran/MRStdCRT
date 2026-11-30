library(MRStdCRT)
source(file.path("helpers", "weighted-reference.R"))

specific_unweighted_reference <- function(data, method, family, corstr,
                                           probability, interactions = FALSE) {
  d <- reference_data(data, probability)
  fixed <- outcome ~ intervention + within_x + between_x + H
  if (interactions) fixed <- update(fixed, . ~ . + intervention:within_x +
                                                       intervention:between_x)
  mixed <- update(fixed, . ~ . + (1 | reference_id))
  model <- switch(method,
    GEE = reference_with_gee_compatibility(geepack::geeglm(
      fixed, d, id = reference_id, family = family, corstr = corstr)),
    LMM = nlme::lme(fixed, random = ~ 1 | reference_id, data = d),
    GLMM = if (family$family == "gaussian")
      lme4::lmer(mixed, data = d, REML = FALSE) else
      lme4::glmer(mixed, data = d, family = family))
  beta <- if (method == "GEE") coef(model) else lme4::fixef(model)
  tau2 <- if (method == "GLMM")
    as.data.frame(lme4::VarCorr(model))$vcov[1] else NA_real_
  predictions <- vapply(c(1, 0), function(a) {
    nd <- d
    nd$intervention <- a
    design <- model.matrix(fixed, nd)
    stopifnot(setequal(colnames(design), names(beta)))
    lp <- drop(design[, names(beta), drop = FALSE] %*% beta)
    if (method == "GEE") family$linkinv(lp)
    else if (method == "LMM" || family$family == "gaussian") lp
    else if (family$family == "binomial")
      plogis(lp / sqrt(1 + 3 * tau2 / pi^2))
    else exp(lp + tau2 / 2)
  }, numeric(nrow(d)))
  reference_aggregate(list(data = d, predictions = predictions))
}

specific_reference <- function(data, method, family, corstr, scale,
                                probability = NULL, interactions = FALSE) {
  if (is.null(probability)) {
    assignments <- data$intervention[!duplicated(data$cluster)]
    probability <- rep(mean(assignments), nrow(data))
  }
  weighted <- reference_aggregate(reference_fitting(data, method, family,
    corstr, interactions = interactions, probability = probability))
  unweighted <- specific_unweighted_reference(data, method, family, corstr,
    probability, interactions)
  means <- rbind(cATE = weighted$means["cATE", ],
                 iATE = unweighted$means["iATE", ])
  list(effect = reference_effect(means, scale), means = means)
}

specific_deleted_reference <- function(data, method, family, corstr, scale,
                                        probability = NULL,
                                        interactions = FALSE) {
  t(vapply(unique(data$cluster), function(id) {
    keep <- data$cluster != id
    specific_reference(data[keep, ], method, family, corstr, scale,
      if (is.null(probability)) NULL else probability[keep], interactions)$effect
  }, numeric(3)))
}

specific_check <- function(data, corstr, scale, probability = NULL,
                            row_probability = probability,
                            interactions = FALSE) {
  family <- gaussian()
  alpha <- .10
  full <- specific_reference(data, "GEE", family, corstr, scale,
                              row_probability, interactions)
  deleted <- specific_deleted_reference(data, "GEE", family, corstr, scale,
                                          row_probability, interactions)
  expected <- reference_inference(full$effect, deleted, scale, alpha)
  formula <- if (interactions) outcome ~ intervention * x + H else
    outcome ~ intervention + x + H
  fit <- MRStdCRT_fit(formula, data, "cluster", "intervention", probability,
    family = family, method = "GEE", corstr = corstr, scale = scale,
    alpha = alpha, model_weights = "estimand_specific")
  assert_close(fit$estimate, expected$estimate)
  assert_close(fit$ics, expected$ics)
  stopifnot(identical(names(fit$ics), c("statistic", "p.value")),
            identical(fit$model_weights, "estimand_specific"),
            identical(rownames(fit$estimate), c("cATE", "iATE")),
            fit$m == length(unique(data$cluster)))
  # The paired difference retains covariance between the two model fits.
  naive_se <- sqrt(sum(expected$se[1:2]^2))
  stopifnot(abs(expected$se[3] - naive_se) > 1e-4)
  if (scale == "RR") {
    logged <- MRStdCRT_fit(formula, data, "cluster", "intervention", probability,
      family = family, method = "GEE", corstr = corstr, scale = scale,
      alpha = alpha, model_weights = "estimand_specific", inference_scale = "log")
    m <- nrow(deleted)
    log_deleted <- log(deleted[, 1:2, drop = FALSE])
    log_se <- sqrt((m - 1) / m *
      colSums(sweep(log_deleted, 2, colMeans(log_deleted))^2))
    cutoff <- qt(1 - alpha / 2, m - 1)
    assert_close(logged$log_se, log_se)
    assert_close(logged$estimate[["CI lower"]],
                  exp(log(full$effect[1:2]) - cutoff * log_se))
    assert_close(logged$estimate[["CI upper"]],
                  exp(log(full$effect[1:2]) + cutoff * log_se))
    assert_close(logged$estimate[["p-value"]],
      2 * pt(abs(log(full$effect[1:2]) / log_se), m - 1, lower.tail = FALSE))
    stopifnot(identical(logged$ics, fit$ics),
              identical(logged$estimate[, 1:2], fit$estimate[, 1:2]))
  }
  invisible(fit)
}

# Named probabilities follow cluster IDs despite shuffled rows and names.
d <- weighted_fixture()
d$outcome <- d$continuous + .25 * d$intervention * d$x
set.seed(1892)
d <- d[sample(nrow(d)), ]
p <- setNames(seq(.4, .65, length.out = 12), as.character(1:12))
specific_check(d, "exchangeable", "RR", probability = p[12:1],
               row_probability = unname(p[as.character(d$cluster)]),
               interactions = TRUE)

# With estimated randomization probabilities, both models use the same
# cluster allocation fraction, recalculated after each deletion.
specific_check(d, "independence", "RD")

expect_weighted_error(MRStdCRT_fit(outcome ~ x, d, "cluster", "intervention",
  method = "GLM", family = gaussian(), corstr = "independence", scale = "RD",
  model_weights = "estimand_specific"), "GEE.*LMM.*GLMM")
expect_weighted_error(MRStdCRT_fit(outcome ~ x, d, "cluster", "intervention",
  method = "GEE", family = gaussian(), corstr = "ar1", scale = "RD",
  model_weights = "estimand_specific"), "independence.*exchangeable")
stopifnot(!"jack" %in% names(formals(MRStdCRT_fit)),
          !"MRStdCRT_point" %in% getNamespaceExports("MRStdCRT"))

cat("Estimand-specific models and paired inference checks passed.\n")

# Only the reported estimand from each model determines the log domain.
# Here weighted iATE exceeds one and unweighted cATE is negative, whereas
# weighted cATE and unweighted iATE remain valid risks in every deletion.
sizes <- c(3, 3, 100, 3, 3, 3)
selected <- data.frame(cluster = rep(seq_along(sizes), sizes))
selected$A <- c(1, 1, 1, 0, 0, 0)[selected$cluster]
selected$y <- c(.2, .2, .95, .4, .5, .6)[selected$cluster]
selected_fit <- function(weight, data = selected) MRStdCRT_fit(
  y ~ 1, data, "cluster", "A", rep(.2, nrow(data)),
  method = "GEE", family = gaussian(), corstr = "independence", scale = "OR",
  model_weights = weight, inference_scale = "log")
expect_weighted_error(selected_fit("inverse_cluster_size"), "iATE.*arm")
expect_weighted_error(selected_fit("none"), "cATE.*arm")
selected_result <- selected_fit("estimand_specific")
selected_reference <- function(data) {
  clusters <- data[!duplicated(data$cluster), ]
  cmeans <- vapply(c(1, 0), function(a) mean(clusters$y[clusters$A == a]), numeric(1))
  imeans <- vapply(c(1, 0), function(a) mean(data$y[data$A == a]), numeric(1))
  reference_effect(rbind(cmeans, imeans), "OR")
}
selected_full <- selected_reference(selected)
selected_deleted <- t(vapply(unique(selected$cluster), function(id)
  selected_reference(selected[selected$cluster != id, ]), numeric(3)))
selected_expected <- reference_inference(selected_full, selected_deleted, "OR")
assert_close(selected_result$estimate[, 1:2], selected_expected$estimate[, 1:2])
assert_close(selected_result$ics, selected_expected$ics)
stopifnot(all(selected_result$estimate[["CI lower"]] > 0),
          all(is.finite(selected_result$log_se)))

cat("Selected-estimand domain checks passed.\n")
