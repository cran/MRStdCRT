library(MRStdCRT)

close_log <- function(actual, expected, tolerance = 1e-9) {
  stopifnot(length(actual) == length(expected),
            all(is.finite(actual)), all(is.finite(expected)),
            max(abs(actual - expected)) <= tolerance)
}

log_error <- function(expr, pattern) {
  error <- tryCatch(force(expr), error = identity)
  stopifnot(inherits(error, "error"),
            grepl(pattern, conditionMessage(error), ignore.case = TRUE))
  invisible(conditionMessage(error))
}

fractional_binomial <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    if (identical(conditionMessage(w), gettextf(
      "non-integer #successes in a %s glm!", "binomial", domain = "R-stats"))) {
      invokeRestart("muffleWarning")
    }
  })
}

# Binary outcomes with heterogeneous cluster sizes and treatment effects.
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(20538796)
sizes_z <- sample(0:2, 24, replace = TRUE, prob = c(.25, .5, .25))
w <- sample(c(-1, 1), 24, replace = TRUE)
b <- sample(c(-1, 1), 24, replace = TRUE)
sizes <- c(8, 16, 32)[sizes_z + 1]
assignment <- rbinom(24, 1, .5)
ids <- rep(seq_along(sizes), sizes)
binary <- data.frame(cluster = ids, A = assignment[ids],
                     Z = sizes_z[ids], W = w[ids], B = b[ids],
                     X = sample(c(-1, 0, 1), length(ids), replace = TRUE,
                                prob = c(.25, .5, .25)))
eta0 <- with(binary, -1.2 + .35 * Z + .25 * W + .35 * X + 1.1 * B)
binary$y <- as.integer(runif(nrow(binary)) <
  plogis(eta0 + binary$A * (.45 + .35 * binary$Z)))

# Fit the cluster-summary model directly and compute both augmented arm means.
# This reference does not use package point-estimation or inference helpers.
glm_reference <- function(data, probability = .5) {
  groups <- split(data, data$cluster)
  summaries <- do.call(rbind, lapply(groups, function(d) {
    data.frame(A = d$A[1], y = mean(d$y), X = mean(d$X),
               Z = d$Z[1], W = d$W[1], N = nrow(d))
  }))
  model <- fractional_binomial(glm(y ~ A + X + Z + W + A:Z,
                                  data = summaries, family = binomial()))
  augmented <- matrix(NA_real_, nrow(summaries), 2)
  for (column in 1:2) {
    a <- c(1, 0)[column]
    counterfactual <- summaries
    counterfactual$A <- a
    predictions <- predict(model, counterfactual, type = "response")
    p <- if (a == 1) probability else 1 - probability
    augmented[, column] <- predictions + (summaries$A == a) / p *
      (summaries$y - predictions)
  }
  rbind(cATE = colMeans(augmented),
        iATE = colSums(summaries$N * augmented) / sum(summaries$N))
}

ratio_reference <- function(means, scale) {
  if (scale == "RR") means[, 1] / means[, 2] else
    (means[, 1] / (1 - means[, 1])) /
      (means[, 2] / (1 - means[, 2]))
}

jackknife_se <- function(estimates) {
  m <- nrow(estimates)
  centered <- sweep(estimates, 2, colMeans(estimates))
  sqrt((m - 1) / m * colSums(centered^2))
}

fit_binary <- function(scale, alpha = .05, inference_scale = "original",
                       data = binary, probability = rep(.5, nrow(data))) {
  fractional_binomial(MRStdCRT_fit(
    y ~ Z + W + X + A:Z, data, "cluster", "A", probability,
    method = "GLM", family = binomial(), corstr = "independence",
    scale = scale, alpha = alpha, inference_scale = inference_scale))
}

full_means <- glm_reference(binary)
deleted_means <- lapply(unique(binary$cluster), function(id) {
  glm_reference(binary[binary$cluster != id, ])
})
stopifnot(all(unlist(c(list(full_means), deleted_means)) > 0),
          all(unlist(c(list(full_means), deleted_means)) < 1))

for (scale in c("RR", "OR")) {
  full <- ratio_reference(full_means, scale)
  deleted <- t(vapply(deleted_means, ratio_reference, numeric(2), scale = scale))
  raw_se <- jackknife_se(deleted)
  log_se <- jackknife_se(log(deleted))
  ics_se <- jackknife_se(matrix(deleted[, 1] - deleted[, 2], ncol = 1))
  ics_statistic <- (full[1] - full[2]) / ics_se
  for (alpha in c(.05, .10)) {
    raw <- fit_binary(scale, alpha)
    fit <- fit_binary(scale, alpha, "log")
    cutoff <- qt(1 - alpha / 2, 23)
    close_log(raw$estimate$Estimate, full)
    close_log(fit$estimate$Estimate, full)
    close_log(fit$estimate[["Std. Error"]], raw_se)
    close_log(fit$log_se, log_se)
    close_log(fit$estimate[["CI lower"]], exp(log(full) - cutoff * log_se))
    close_log(fit$estimate[["CI upper"]], exp(log(full) + cutoff * log_se))
    close_log(fit$estimate[["p-value"]],
              2 * pt(abs(log(full) / log_se), 23, lower.tail = FALSE))
    close_log(raw$estimate[["CI lower"]], full - cutoff * raw_se)
    close_log(raw$estimate[["CI upper"]], full + cutoff * raw_se)
    close_log(raw$estimate[["p-value"]],
              2 * pt(abs((full - 1) / raw_se), 23, lower.tail = FALSE))
    close_log(fit$ics, raw$ics)
    close_log(fit$ics, c(ics_statistic,
              2 * pt(abs(ics_statistic), 23, lower.tail = FALSE)))
    stopifnot(identical(raw$inference_scale, "original"), is.null(raw$log_se),
              identical(fit$inference_scale, "log"),
              identical(names(fit$log_se), c("cATE", "iATE")),
              identical(names(fit$estimate), names(raw$estimate)),
              all(fit$estimate[["CI lower"]] > 0))
    printed <- capture.output(returned <- summary(fit))
    stopifnot(identical(returned, fit), any(grepl("log", printed)),
              any(grepl(paste0(100 * (1 - alpha), "% CI"), printed,
                        fixed = TRUE)))
    if (scale == "OR" && alpha == .05) {
      stopifnot(all(raw$estimate[["CI lower"]] < 0),
                max(abs(log_se - raw_se / full)) > .01)
    }
  }
}

# RD keeps its existing inference, and an explicit log request is rejected.
log_error(fit_binary("RD", inference_scale = "log"), "RR|OR")
log_error(fit_binary("RR", inference_scale = "identity"), "arg|inference")
rd <- fit_binary("RD")
legacy <- rd
legacy$inference_scale <- NULL
legacy$log_se <- NULL
stopifnot(identical(capture.output(summary(rd)), capture.output(summary(legacy))))

# Domain checks concern the aggregated potential-outcome means, not just a
# positive ratio: two negative means or two risks above one can give one.
domain_data <- data.frame(cluster = rep(1:6, 4:9))
domain_data$A <- as.integer(domain_data$cluster %% 2 == 0)
domain_fit <- function(outcomes, scale) {
  d <- domain_data
  d$y <- outcomes[d$cluster]
  MRStdCRT_fit(y ~ 1, d, "cluster", "A", rep(.5, nrow(d)),
    method = "GLM", family = gaussian(), corstr = "independence",
    scale = scale, inference_scale = "log")
}
log_error(domain_fit(-seq_len(6), "RR"), "Full-data.*GLM.*gaussian")
log_error(domain_fit(2 + seq_len(6) / 10, "OR"), "Full-data.*GLM.*gaussian")
# The full-data means are positive, but deleting cluster 6 makes the
# treated mean negative. No deletion is discarded or replaced.
log_error(domain_fit(c(.6, -1, .7, -1, .8, 5), "RR"),
          "Jackknife.*6.*GLM.*gaussian")
# All full-data risks are in (0,1), but the deletion omitting cluster 2 is not.
log_error(domain_fit(c(.2, -1, .3, 1.2, .4, 1.3), "OR"),
          "Jackknife.*2.*GLM.*gaussian")

# Deleting the only cluster with a count above one does not change the
# outcome type. Its deleted-sample mean may still legitimately exceed one.
count_sizes <- 4 * seq_len(6)
count_data <- data.frame(cluster = rep(seq_len(6), count_sizes))
count_data$A <- c(0, 1, 1, 1, 1, 0)[count_data$cluster]
count_data$y <- unlist(Map(function(pattern, size) rep(pattern, length.out = size),
  list(2, c(0, 0, 1, 1), c(0, 1, 1, 1), 1, 1, c(0, 0, 1, 1)), count_sizes))
count_probabilities <- c(.5, .8, .8, .1, .1, .5)[count_data$cluster]
fit_count <- function(inference_scale) {
  MRStdCRT_fit(y ~ 1, count_data, "cluster", "A", count_probabilities,
    method = "GLM", family = gaussian(), corstr = "independence",
    scale = "RR", inference_scale = inference_scale)
}
count_log <- fit_count("log")
count_original <- fit_count("original")
stopifnot(all(count_data$y[count_data$cluster != 1] %in% c(0, 1)),
          all(is.finite(count_log$log_se)), all(count_log$log_se > 0),
          all(count_log$estimate[["CI lower"]] > 0),
          identical(count_log$estimate[, 1:2], count_original$estimate[, 1:2]),
          identical(count_log$ics, count_original$ics))

cat("Log-scale inference and original-scale compatibility checks passed.\n")
