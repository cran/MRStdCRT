library(MRStdCRT)

assert_equal <- function(actual, expected, tolerance = 1e-8) {
  stopifnot(isTRUE(all.equal(actual, expected, tolerance = tolerance)))
}

point_estimate <- getFromNamespace("MRStdCRT_point", "MRStdCRT")

set.seed(2801)
sizes <- 5:14
assignment <- as.integer(seq_along(sizes) %in% c(1, 3, 6, 9))
dat <- data.frame(id = rep(seq_along(sizes), sizes))
dat$A <- assignment[dat$id]
dat$x <- rnorm(nrow(dat)) + dat$id / 8
dat$y <- 2 + dat$A * (0.4 + dat$id / 10) + 0.6 * dat$x +
  sin(dat$id) + dat$id^2 / 30 + rnorm(nrow(dat), sd = 0.5)
cluster_prob <- seq(0.25, 0.7, length.out = length(sizes))
row_prob <- cluster_prob[dat$id]
normal_family <- gaussian()

fit_normal <- function(data, prob) {
  MRStdCRT_fit(y ~ x, data = data, cluster = "id", trt = "A",
               trtprob = prob, method = "GLM", family = normal_family,
               corstr = "independence", scale = "RD")
}

point_normal <- function(data, prob) {
  point_estimate(y ~ x, data = data, cluster = "id", trt = "A",
                 trtprob = prob, method = "GLM", family = normal_family,
                 corstr = "independence", scale = "RD")[[3]]
}

# Probability vectors must remain attached to their original observations.
reference <- fit_normal(dat, row_prob)
permutation <- sample.int(nrow(dat))
shuffled <- dat[permutation, ]
assert_equal(fit_normal(shuffled, row_prob[permutation]), reference)

named_prob <- setNames(cluster_prob, seq_along(sizes))
named_prob <- named_prob[rev(seq_along(sizes))]
assert_equal(fit_normal(shuffled, named_prob), reference)
assert_equal(fit_normal(shuffled, cluster_prob[unique(shuffled$id)]),
             reference)

# NULL estimates P(A = 1) over clusters, regardless of cluster size or arm.
stopifnot(mean(assignment) == 0.4, abs(mean(dat$A) - 0.4) > 0.01)
estimated_prob <- fit_normal(dat, NULL)
fixed_prob <- fit_normal(dat, rep(0.4, nrow(dat)))
assert_equal(estimated_prob$estimate$Estimate, fixed_prob$estimate$Estimate)

clusters <- unique(dat$id)
deleted_estimated <- vapply(clusters, function(id) {
  reduced <- dat[dat$id != id, ]
  p <- mean(reduced$A[!duplicated(reduced$id)])
  point_normal(reduced, rep(p, nrow(reduced)))
}, numeric(3))
deleted_fixed <- vapply(clusters, function(id) {
  keep <- dat$id != id
  point_normal(dat[keep, ], row_prob[keep])
}, numeric(3))

classic_se <- function(deleted) {
  centered <- sweep(deleted, 1, rowMeans(deleted))
  sqrt((ncol(deleted) - 1) / ncol(deleted) * rowSums(centered^2))
}
se_estimated <- classic_se(deleted_estimated)
se_fixed <- classic_se(deleted_fixed)
assert_equal(estimated_prob$estimate$`Std. Error`, se_estimated[1:2])
assert_equal(reference$estimate$`Std. Error`, se_fixed[1:2])
assert_equal(estimated_prob$ics[["statistic"]],
             diff(estimated_prob$estimate$Estimate[c(2, 1)]) /
               se_estimated[3])
stopifnot(!"jack" %in% names(formals(MRStdCRT_fit)))

# Independent mixed-model fits and augmented cluster means verify prediction.
set.seed(9191)
mixed_sizes <- 20:35
mixed <- data.frame(id = rep(seq_along(mixed_sizes), mixed_sizes))
mixed$A <- rep(c(0, 1, 1, 0), 4)[mixed$id]
random_intercept <- rnorm(length(mixed_sizes), sd = 1.3)
mixed$x <- rnorm(nrow(mixed)) + sin(mixed$id)
mixed$xb <- ave(mixed$x, mixed$id)
mixed$xc <- mixed$x - mixed$xb
mixed$continuous <- 2 + 0.7 * mixed$A + 0.6 * mixed$x +
  random_intercept[mixed$id] + rnorm(nrow(mixed), sd = 0.6)
mixed$binary <- rbinom(nrow(mixed), 1,
  plogis(-0.5 + 0.45 * mixed$A + 0.5 * mixed$x +
           random_intercept[mixed$id]))
mixed$count <- rpois(nrow(mixed),
  exp(0.4 + 0.25 * mixed$A + 0.2 * mixed$x +
        0.6 * random_intercept[mixed$id]))
mixed_prob <- seq(0.3, 0.65, length.out = length(mixed_sizes))[mixed$id]

without_fallback <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    if (grepl("non-parametric estimators", conditionMessage(w), fixed = TRUE)) {
      stop("A mixed-model regression unexpectedly used the fallback estimator.")
    }
  })
}

augmented_estimate <- function(data, p, prediction1, prediction0) {
  ids <- unique(data$id)
  cluster_mean <- function(x) {
    vapply(ids, function(id) mean(x[data$id == id]), numeric(1))
  }
  observed <- cluster_mean(data$y)
  treated <- cluster_mean(data$A)
  probability <- cluster_mean(p)
  q1 <- cluster_mean(prediction1)
  q0 <- cluster_mean(prediction0)
  mu1 <- q1 + treated / probability * (observed - q1)
  mu0 <- q0 + (1 - treated) / (1 - probability) * (observed - q0)
  n <- vapply(ids, function(id) sum(data$id == id), numeric(1))
  cate <- mean(mu1) - mean(mu0)
  iate <- weighted.mean(mu1, n) - weighted.mean(mu0, n)
  c(cate, iate, cate - iate)
}

for (outcome in c("continuous", "binary", "count")) {
  mixed$y <- mixed[[outcome]]
  model_family <- switch(outcome,
    continuous = gaussian(), binary = binomial(), count = poisson())
  independent_model <- if (outcome == "continuous") {
    lme4::lmer(y ~ A + xc + xb + (1 | id), data = mixed, REML = FALSE)
  } else {
    lme4::glmer(y ~ A + xc + xb + (1 | id), data = mixed,
               family = model_family)
  }
  random_variance <- as.numeric(lme4::VarCorr(independent_model)$id)
  stopifnot(random_variance > 0.05)
  link1 <- predict(independent_model, newdata = transform(mixed, A = 1),
                   re.form = NA)
  link0 <- predict(independent_model, newdata = transform(mixed, A = 0),
                   re.form = NA)
  marginal <- switch(outcome,
    continuous = function(x) x,
    binary = function(x) plogis(x / sqrt(1 + 3 * random_variance / pi^2)),
    count = function(x) exp(x + random_variance / 2))
  expected <- augmented_estimate(mixed, mixed_prob,
                                 marginal(link1), marginal(link0))
  actual <- without_fallback(point_estimate(
    y ~ x, data = mixed, cluster = "id", trt = "A", trtprob = mixed_prob,
    method = "GLMM", family = model_family, corstr = "independence",
    scale = "RD"))[[3]]
  stopifnot(all(is.finite(actual)))
  assert_equal(actual, expected, tolerance = 1e-6)

  fallback <- augmented_estimate(mixed, mixed_prob,
                                 rep(0, nrow(mixed)), rep(0, nrow(mixed)))
  stopifnot(max(abs(expected - fallback)) > 1e-3)

  if (outcome == "continuous") {
    mixed_fit <- without_fallback(MRStdCRT_fit(
      y ~ x, data = mixed, cluster = "id", trt = "A", trtprob = mixed_prob,
      method = "GLMM", family = model_family, corstr = "independence",
      scale = "RD"))
    stopifnot(all(is.finite(as.matrix(mixed_fit$estimate))),
              all(is.finite(mixed_fit$ics)))
    assert_equal(mixed_fit$estimate$Estimate, expected[1:2], tolerance = 1e-6)
  }
}

# Ratio effects use one as the no-effect value.
mixed$y <- mixed$binary
for (effect_scale in c("RR", "OR")) {
  ratio_fit <- MRStdCRT_fit(
    y ~ x, data = mixed, cluster = "id", trt = "A",
    trtprob = rep(0.5, nrow(mixed)), method = "GEE", family = binomial(),
    corstr = "independence", scale = effect_scale)
  statistic <- (ratio_fit$estimate$Estimate - 1) /
    ratio_fit$estimate$`Std. Error`
  expected_p <- 2 * pt(abs(statistic), df = ratio_fit$m - 1,
                       lower.tail = FALSE)
  assert_equal(ratio_fit$estimate$`p-value`, expected_p)
}

# Summary labels follow the requested confidence level and retain four columns.
for (level_alpha in c(0.05, 0.10, 0.01)) {
  level_fit <- MRStdCRT_fit(
    y ~ x, data = dat, cluster = "id", trt = "A", trtprob = row_prob,
    method = "GLM", family = normal_family, corstr = "independence",
    scale = "RD", alpha = level_alpha)
  printed <- capture.output(result <- withVisible(summary(level_fit)))
  header <- paste0("Estimate\\s+Std\\. Error\\s+", 100 * (1 - level_alpha),
                   "% CI\\s+p-value")
  stopifnot(any(grepl(header, printed)), !result$visible)
  assert_equal(result$value, level_fit)
  critical <- qt(1 - level_alpha / 2, df = level_fit$m - 1)
  assert_equal(level_fit$estimate$`CI lower`,
               level_fit$estimate$Estimate -
                 critical * level_fit$estimate$`Std. Error`)
  assert_equal(level_fit$estimate$`CI upper`,
               level_fit$estimate$Estimate +
                 critical * level_fit$estimate$`Std. Error`)
}
legacy_fit <- reference
legacy_fit$alpha <- NULL
printed <- capture.output(summary(legacy_fit))
stopifnot(any(grepl("Estimate\\s+Std\\. Error\\s+95% CI\\s+p-value", printed)))

expect_validation_error <- function(expr, pattern) {
  warned <- FALSE
  result <- tryCatch(withCallingHandlers(expr, warning = function(w) {
    warned <<- TRUE
    invokeRestart("muffleWarning")
  }), error = identity)
  stopifnot(inherits(result, "error"), !warned,
            grepl(pattern, conditionMessage(result), ignore.case = TRUE))
}

# Supported formulas preserve treatment interactions and precomputed terms.
formula_data <- transform(dat, z = cos(id) + x / 5, x_sq = x^2)
formula_point <- function(formula) {
  point_estimate(formula, data = formula_data, cluster = "id", trt = "A",
                 trtprob = row_prob, method = "GLM", family = normal_family,
                 corstr = "independence", scale = "RD")[[3]]
}
cluster_summary <- aggregate(cbind(y, A, x, z, x_sq) ~ id,
                             data = formula_data, FUN = mean)
independent_point <- function(formula) {
  model <- lm(formula, data = cluster_summary)
  prediction1 <- predict(model, newdata = transform(cluster_summary, A = 1))
  prediction0 <- predict(model, newdata = transform(cluster_summary, A = 0))
  index <- match(formula_data$id, cluster_summary$id)
  augmented_estimate(formula_data, row_prob,
                      prediction1[index], prediction0[index])
}
interaction_estimate <- independent_point(y ~ A + x + A:x)
assert_equal(formula_point(y ~ x + A:x), interaction_estimate)
assert_equal(formula_point(y ~ A * x), interaction_estimate)
assert_equal(formula_point(y ~ x), independent_point(y ~ A + x))
assert_equal(formula_point(y ~ x_sq), independent_point(y ~ A + x_sq))
assert_equal(formula_point(y ~ x + x_sq),
             independent_point(y ~ A + x + x_sq))
stopifnot(max(abs(interaction_estimate - formula_point(y ~ x))) > 1e-4,
          max(abs(formula_point(y ~ x_sq) - formula_point(y ~ x))) > 1e-4)

unsupported_formulas <- list(
  log(y) ~ x,
  y ~ I(x^2),
  y ~ x + z + x:z,
  y ~ A * x * z,
  y ~ x + z + A:x:z,
  y ~ x + offset(z),
  y ~ .,
  y ~ 0 + x,
  y ~ x - 1,
  y ~ x + z - z,
  y ~ A:x
)
for (unsupported in unsupported_formulas) {
  expect_validation_error(formula_point(unsupported), "formula")
  expect_validation_error(MRStdCRT_fit(
    unsupported, data = formula_data, cluster = "id", trt = "A",
    trtprob = row_prob, method = "GLM", family = normal_family,
    corstr = "independence", scale = "RD"), "formula")
}

# Invalid design inputs must fail validation before fitting a model.
for (invalid in c(0, 1, -0.1, 1.1, Inf, -Inf, NA_real_, NaN)) {
  bad_prob <- row_prob
  bad_prob[1] <- invalid
  expect_validation_error(fit_normal(dat, bad_prob), "trtprob|probabil")
  expect_validation_error(point_normal(dat, bad_prob), "trtprob|probabil")
}
for (bad_prob in list(as.character(row_prob), factor(row_prob))) {
  expect_validation_error(fit_normal(dat, bad_prob), "trtprob|probabil")
  expect_validation_error(point_normal(dat, bad_prob), "trtprob|probabil")
}
bad_prob <- row_prob
bad_prob[1] <- bad_prob[1] + 0.05
expect_validation_error(fit_normal(dat, bad_prob), "trtprob|probabil")
expect_validation_error(point_normal(dat, bad_prob), "trtprob|probabil")

for (invalid in c(2, -1, Inf, NA_real_, NaN)) {
  bad_data <- dat
  bad_data$A[1] <- invalid
  expect_validation_error(fit_normal(bad_data, row_prob), "treatment|trt")
  expect_validation_error(point_normal(bad_data, row_prob), "treatment|trt")
}
for (bad_treatment in list(as.character(dat$A), factor(dat$A))) {
  bad_data <- dat
  bad_data$A <- bad_treatment
  expect_validation_error(fit_normal(bad_data, row_prob), "treatment|trt")
  expect_validation_error(point_normal(bad_data, row_prob), "treatment|trt")
}
bad_data <- dat
bad_data$A[1] <- 1 - bad_data$A[1]
expect_validation_error(fit_normal(bad_data, row_prob), "treatment|trt")
expect_validation_error(point_normal(bad_data, row_prob), "treatment|trt")
logical_data <- dat
logical_data$A <- as.logical(logical_data$A)
assert_equal(fit_normal(logical_data, row_prob), reference)

bad_data <- dat
bad_data$id[1] <- NA_integer_
expect_validation_error(fit_normal(bad_data, row_prob), "cluster")
expect_validation_error(point_normal(bad_data, row_prob), "cluster")

for (invalid_name in c("1", "unknown", "", NA_character_)) {
  bad_prob <- setNames(cluster_prob, seq_along(sizes))
  names(bad_prob)[2] <- invalid_name
  expect_validation_error(fit_normal(dat, bad_prob), "trtprob|probabil")
}
