reference_with_gee_compatibility <-
  getFromNamespace("mrs_with_gee_compatibility", "MRStdCRT")

weighted_fixture <- function(seed = 68213L, sizes = rep(c(18L, 25L, 33L), 4L)) {
  set.seed(seed)
  m <- length(sizes)
  cluster <- rep(seq_len(m), sizes)
  treatment <- rep(rep(0:1, length.out = m), sizes)
  b <- rep(rep(c(-1.4, -0.7, 0, 0.2, 0.8, 1.5), each = 2), sizes)
  h <- rep(rnorm(m, sd = 0.5), sizes)
  x <- rep(rnorm(m, sd = 0.4), sizes) + rnorm(sum(sizes), sd = 0.7)
  mean_y <- 3 + 0.5 * treatment + 0.3 * x + 0.2 * h + b
  data.frame(cluster = cluster, intervention = treatment, x = x, H = h,
             continuous = mean_y + rnorm(sum(sizes), sd = 0.8),
             binary = rbinom(sum(sizes), 1, plogis(-0.2 + 0.5 * treatment +
                               0.3 * x + 0.2 * h + b)),
             count = rpois(sum(sizes), exp(0.2 + 0.3 * treatment +
                              0.15 * x + 0.1 * h + 0.7 * b)))
}

reference_data <- function(data, probability = rep(0.5, nrow(data))) {
  ord <- order(data$cluster)
  d <- data[ord, , drop = FALSE]
  d$reference_probability <- probability[ord]
  d$between_x <- ave(d$x, d$cluster, FUN = mean)
  d$within_x <- d$x - d$between_x
  d$reference_n <- ave(rep(1, nrow(d)), d$cluster, FUN = sum)
  d$reference_unit_weight <- 1
  d$reference_cluster_weight <- 1 / d$reference_n
  d$reference_id <- as.integer(factor(d$cluster))
  d
}

reference_fitting <- function(data, method = "GEE", family = gaussian(),
                              corstr = "exchangeable", interactions = FALSE,
                              probability = rep(0.5, nrow(data)),
                              conditional_weights = TRUE) {
  d <- reference_data(data, probability)
  fixed <- outcome ~ intervention + within_x + between_x + H
  if (interactions) fixed <- update(fixed, . ~ . + intervention:within_x +
                                                       intervention:between_x)
  if (method == "GEE") {
    fit <- withCallingHandlers(
      reference_with_gee_compatibility(geepack::geeglm(
        fixed, d, id = reference_id, family = family,
        corstr = corstr, weights = reference_cluster_weight)),
      warning = function(w) {
        if (family$family == "binomial" && identical(conditionMessage(w),
            gettextf("non-integer #successes in a %s glm!", "binomial",
                     domain = "R-stats"))) invokeRestart("muffleWarning")
        else stop(conditionMessage(w), call. = FALSE)
      })
    stopifnot(fit$geese$error == 0L, all(is.finite(coef(fit))))
    beta <- coef(fit)
    tau2 <- residual_variance <- NA_real_
  } else {
    mixed <- update(fixed, . ~ . + (1 | reference_id))
    weights <- if (conditional_weights)
      c("reference_unit_weight", "reference_cluster_weight") else
      c("reference_cluster_weight", "reference_cluster_weight")
    fit <- WeMix::mix(mixed, d, weights = weights, cWeights = conditional_weights,
                     family = if (family$family == "gaussian") NULL else family,
                     max_iteration = 100L, nQuad = 13L)
    beta <- fit$coef
    variance_rows <- fit$varDF
    tau2 <- variance_rows$vcov[variance_rows$grp == "reference_id" &
                              variance_rows$var1 == "(Intercept)" &
                              is.na(variance_rows$var2)]
    residual_variance <- if (family$family == "gaussian")
      variance_rows$vcov[variance_rows$grp == "Residual"] else NA_real_
    stopifnot(length(tau2) == 1L, is.finite(tau2), tau2 >= 0,
              all(is.finite(beta)))
  }
  predictions <- vapply(c(1, 0), function(a) {
    nd <- d
    nd$intervention <- a
    design <- model.matrix(fixed, nd)
    stopifnot(setequal(colnames(design), names(beta)))
    lp <- drop(design[, names(beta), drop = FALSE] %*% beta)
    if (method == "GEE") family$linkinv(lp)
    else switch(family$link,
      identity = lp,
      logit = plogis(lp / sqrt(1 + 3 * tau2 / pi^2)),
      log = exp(lp + tau2 / 2))
  }, numeric(nrow(d)))
  stopifnot(all(is.finite(predictions)))
  list(data = d, model = fit, beta = beta, tau2 = tau2,
       residual_variance = residual_variance, predictions = predictions,
       fixed = fixed)
}

reference_aggregate <- function(fitted) {
  d <- fitted$data
  ids <- unique(d$cluster)
  cluster_mean <- function(x) vapply(ids, function(id)
    mean(x[d$cluster == id]), numeric(1))
  eta <- apply(fitted$predictions, 2, cluster_mean)
  observed <- cluster_mean(d$outcome)
  treatment <- cluster_mean(d$intervention)
  probability <- cluster_mean(d$reference_probability)
  sizes <- vapply(ids, function(id) sum(d$cluster == id), numeric(1))
  correction <- cbind(treatment / probability * (observed - eta[, 1]),
                 (1 - treatment) / (1 - probability) * (observed - eta[, 2]))
  r <- eta + correction
  aggregate <- function(x) rbind(cATE = colMeans(x),
                          iATE = colSums(sizes * x) / sum(sizes))
  list(means = aggregate(r), gcomp = aggregate(eta),
       correction = aggregate(correction), eta = eta, augmented = r)
}

reference_effect <- function(means, scale = "RD") {
  effect <- switch(scale,
    RD = means[, 1] - means[, 2],
    RR = means[, 1] / means[, 2],
    OR = (means[, 1] / (1 - means[, 1])) /
      (means[, 2] / (1 - means[, 2])))
  unname(c(effect, effect[1] - effect[2]))
}

reference_inference <- function(full, deleted, scale, alpha = 0.05) {
  m <- nrow(deleted)
  centered <- sweep(deleted, 2, colMeans(deleted))
  se <- sqrt((m - 1) / m * colSums(centered^2))
  critical <- qt(1 - alpha / 2, m - 1)
  null <- if (scale == "RD") 0 else 1
  estimate <- cbind(full[1:2], se[1:2], full[1:2] - critical * se[1:2],
                    full[1:2] + critical * se[1:2],
                    2 * pt(abs((full[1:2] - null) / se[1:2]),
                           m - 1, lower.tail = FALSE))
  statistic <- full[3] / se[3]
  list(estimate = estimate,
       ics = c(statistic, 2 * pt(abs(statistic), m - 1, lower.tail = FALSE)),
       se = se)
}

assert_close <- function(actual, expected, absolute = 1e-8, relative = 1e-8,
                         label = "numeric comparison") {
  actual <- as.numeric(unlist(actual, use.names = FALSE))
  expected <- as.numeric(unlist(expected, use.names = FALSE))
  stopifnot(length(actual) == length(expected), all(is.finite(actual)),
            all(is.finite(expected)))
  difference <- abs(actual - expected)
  limit <- absolute + relative * abs(expected)
  if (any(difference > limit)) {
    stop(label, ": maximum absolute difference = ", format(max(difference), digits = 10),
         "; maximum tolerance ratio = ", format(max(difference / limit), digits = 10),
         call. = FALSE)
  }
  invisible(max(difference))
}

package_point <- function(data, method = "GEE", family = gaussian(),
                          corstr = "exchangeable", scale = "RD",
                          probability = rep(0.5, nrow(data)),
                          formula = outcome ~ intervention + x + H) {
  getFromNamespace("MRStdCRT_point", "MRStdCRT")(
    formula, data, "cluster", "intervention", probability,
    family = family, method = method, corstr = corstr, scale = scale,
    model_weights = "inverse_cluster_size")[[3]]
}

package_fit <- function(data, method = "GEE", family = gaussian(),
                        corstr = "exchangeable", scale = "RD",
                        probability = rep(0.5, nrow(data)),
                        formula = outcome ~ intervention + x + H, ...) {
  MRStdCRT::MRStdCRT_fit(formula, data, "cluster", "intervention", probability,
    family = family, method = method, corstr = corstr, scale = scale,
    model_weights = "inverse_cluster_size", ...)
}

recover_means <- function(rd, rr) {
  mu0 <- rd[1:2] / (rr[1:2] - 1)
  cbind(mu0 * rr[1:2], mu0)
}

expect_weighted_error <- function(expr, pattern) {
  invisible(capture.output(error <- tryCatch(force(expr), error = identity)))
  if (!inherits(error, "error") ||
      !grepl(pattern, conditionMessage(error), ignore.case = TRUE)) {
    stop("Expected error matching: ", pattern,
         if (inherits(error, "error")) paste0("; got: ", conditionMessage(error)),
         call. = FALSE)
  }
  invisible(conditionMessage(error))
}

compare_internal_predictions <- function(reference, method, family, corstr,
                                         interactions = FALSE,
                                         tolerance = 1e-7) {
  d <- reference$data
  internal <- data.frame(cluster = d$reference_id, A = d$intervention,
                         Y = d$outcome, X1 = d$x, X2 = d$H,
                         X1c = d$within_x, X1b = d$between_x,
                         N = d$reference_n)
  fixed <- Y ~ A + X1c + X1b + X2
  if (interactions) fixed <- update(fixed, . ~ . + A:X1c + A:X1b)
  actual <- if (method == "GEE") {
    getFromNamespace("mrs_weighted_gee_predictions", "MRStdCRT")(
      fixed, internal, family, corstr)
  } else {
    getFromNamespace("mrs_weighted_mixed_predictions", "MRStdCRT")(
      fixed, internal, family)
  }
  rename <- c("(Intercept)" = "(Intercept)", intervention = "A",
              within_x = "X1c", between_x = "X1b", H = "X2",
              "intervention:within_x" = "A:X1c",
              "intervention:between_x" = "A:X1b")
  expected_beta <- setNames(reference$beta, rename[names(reference$beta)])
  actual_beta <- attr(actual, "coefficients")
  stopifnot(setequal(names(actual_beta), names(expected_beta)))
  delta <- c(coefficients = assert_close(actual_beta[names(expected_beta)],
                   expected_beta, tolerance, tolerance, "weighted coefficients"),
             predictions = assert_close(actual, reference$predictions,
                   tolerance, tolerance, "individual counterfactual predictions"))
  if (method != "GEE") {
    expected_variance <- c(random_intercept = reference$tau2)
    if (family$family == "gaussian") expected_variance <- c(expected_variance,
                                                    residual = reference$residual_variance)
    delta <- c(delta, variances = assert_close(
      attr(actual, "variances")[names(expected_variance)], expected_variance,
      tolerance, tolerance, "weighted variance parameters"))
  } else if (corstr == "exchangeable") {
    delta <- c(delta, correlation = assert_close(attr(actual, "working_correlation"),
                     reference$model$geese$alpha, tolerance, tolerance,
                     "working correlation"))
  }
  delta
}

reference_cs_gee <- function(data, family, corstr = "exchangeable") {
  data <- data[order(data$cluster), ]
  data$Freq <- ave(rep(1, nrow(data)), data$cluster, FUN = sum)
  data$reference_weight <- 1 / data$Freq
  data$reference_id <- as.integer(factor(data$cluster))
  data$reference_probability <- 0.5
  model <- withCallingHandlers(
    reference_with_gee_compatibility(geepack::geeglm(
      outcome ~ intervention * Freq, data = data,
      id = reference_id, weights = reference_weight, family = family,
      corstr = corstr)), warning = function(w) {
        if (family$family == "binomial" && identical(conditionMessage(w),
            gettextf("non-integer #successes in a %s glm!", "binomial",
                     domain = "R-stats"))) invokeRestart("muffleWarning")
        else stop(conditionMessage(w), call. = FALSE)
      })
  stopifnot(model$geese$error == 0L)
  predictions <- vapply(c(1, 0), function(a) {
    nd <- data
    nd$intervention <- a
    predict(model, nd, type = "response")
  }, numeric(nrow(data)))
  reference_aggregate(list(data = data, predictions = predictions))
}
