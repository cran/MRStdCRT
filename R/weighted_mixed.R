mrs_weighted_mixed_predictions <- function(formula, data, family) {
  data <- as.data.frame(data)
  weight_names <- make.unique(c(names(data), "mrs_unit_weight",
                               "mrs_cluster_weight"))
  weight_names <- weight_names[seq.int(length(weight_names) - 1L,
                                      length(weight_names))]
  data[[weight_names[1L]]] <- 1
  data[[weight_names[2L]]] <- 1 / data$N
  data$cluster <- factor(data$cluster)
  formula_re <- stats::update(formula, . ~ . + (1 | cluster))
  linear <- identical(family$family, "gaussian")

  model <- withCallingHandlers(
    WeMix::mix(
      formula = formula_re, data = data, weights = weight_names,
      cWeights = TRUE, center_group = NULL, center_grand = NULL,
      family = if (linear) NULL else family,
      max_iteration = 100, nQuad = 13L
    ),
    warning = function(w) {
      # Coefficient/variance standard errors are not used for MRS inference.
      se_warning <- paste0("Numerical instability in estimating the standard ",
                           "error of variance terms. Consider the variance ",
                           "term standard errors approximate.")
      if (!identical(conditionMessage(w), se_warning)) {
        stop("WeMix backend warning: ", conditionMessage(w), call. = FALSE)
      }
    })
  beta <- model$coef
  design <- stats::model.matrix(formula, data = data)
  if (!inherits(model, "WeMixResults") || !is.numeric(beta) ||
      any(!is.finite(beta)) || is.null(names(beta)) ||
      anyDuplicated(names(beta)) ||
      !setequal(colnames(design), names(beta))) {
    stop("WeMix returned invalid or incomplete fixed-effects coefficients.",
         call. = FALSE)
  }
  if (nrow(design) != nrow(data) || model$levels != 2L ||
      length(model$ngroups) != 2L || model$ngroups[1L] != nrow(data) ||
      model$ngroups[2L] != nlevels(data$cluster)) {
    stop("WeMix changed the observations or random-intercept model structure.",
         call. = FALSE)
  }

  variance <- model$varDF
  if (!is.data.frame(variance) ||
      !all(c("grp", "var1", "var2", "vcov", "level") %in%
           names(variance))) {
    stop("WeMix did not return an identifiable random-intercept variance.",
         call. = FALSE)
  }
  intercept <- which(variance$grp == "cluster" &
                       !is.na(variance$var1) &
                       variance$var1 == "(Intercept)" &
                       is.na(variance$var2) & variance$level == 2L)
  if (length(intercept) != 1L ||
      nrow(variance) != if (linear) 2L else 1L) {
    stop("WeMix changed or omitted the cluster random intercept.", call. = FALSE)
  }
  tau2 <- variance$vcov[intercept]
  if (length(tau2) != 1L || !is.finite(tau2) || tau2 < 0 ||
      length(model$theta) != 1L || !is.finite(model$theta)) {
    stop("WeMix returned an invalid random-intercept variance.", call. = FALSE)
  }
  residual_variance <- NULL
  if (linear) {
    residual_variance <- variance$vcov[variance$grp == "Residual"]
    if (length(residual_variance) != 1L ||
        !is.finite(residual_variance) || residual_variance <= 0 ||
        !isTRUE(all.equal(tau2, unname(model$theta^2 * residual_variance),
                         tolerance = 1e-8))) {
      stop("WeMix returned invalid Gaussian variance components.", call. = FALSE)
    }
    likelihood <- function(par) as.numeric(model$lnlf(par)$lnl)
    parameter <- model$theta
  } else {
    if (tau2 == 0 ||
        !isTRUE(all.equal(tau2, unname(model$theta^2), tolerance = 1e-8))) {
      stop(paste0("The WeMix nonlinear random-intercept variance is at an ",
                  "unverifiable numerical boundary."), call. = FALSE)
    }
    likelihood <- function(par) {
      as.numeric(model$lnlf(c(par[-length(par)], par[length(par)]^2)))
    }
    parameter <- c(beta, sqrt(tau2))
  }
  mrs_check_mixed_likelihood(likelihood, parameter, model$lnl)

  predict_arm <- function(a) {
    newdata <- data
    newdata$A <- a
    mm <- stats::model.matrix(formula, data = newdata)
    if (nrow(mm) != nrow(data) || !setequal(colnames(mm), names(beta))) {
      stop("The counterfactual design matrix does not match the weighted fit.",
           call. = FALSE)
    }
    predictor <- as.numeric(mm[, names(beta), drop = FALSE] %*% beta)
    value <- if (linear) {
      predictor
    } else if (identical(family$link, "logit")) {
      stats::plogis(predictor / sqrt(1 + 3 * tau2 / pi^2))
    } else {
      exp(predictor + tau2 / 2)
    }
    if (length(value) != nrow(data) || any(!is.finite(value))) {
      stop("The weighted mixed model returned invalid marginal predictions.",
           call. = FALSE)
    }
    value
  }
  result <- cbind(eta1 = predict_arm(1), eta0 = predict_arm(0))
  attr(result, "coefficients") <- beta
  attr(result, "variances") <- c(random_intercept = tau2,
                                if (linear) c(residual = residual_variance))
  result
}

mrs_check_mixed_likelihood <- function(likelihood, parameter, reported) {
  # WeMix does not return an optimizer status; check its returned likelihood.
  value <- likelihood(parameter)
  if (length(value) != 1L || !is.finite(value) ||
      length(reported) != 1L || !is.finite(reported) ||
      abs(value - reported) > 1e-7 * (1 + abs(reported))) {
    stop("The weighted mixed-model likelihood could not be verified.",
         call. = FALSE)
  }
  step <- (1 + abs(parameter)) * .Machine$double.eps^0.25
  gradient <- curvature <- numeric(length(parameter))
  for (j in seq_along(parameter)) {
    plus <- minus <- parameter
    plus[j] <- plus[j] + step[j]
    minus[j] <- minus[j] - step[j]
    upper <- likelihood(plus)
    lower <- likelihood(minus)
    gradient[j] <- (upper - lower) / (2 * step[j])
    curvature[j] <- (upper - 2 * value + lower) / step[j]^2
  }
  scaled_score <- abs(gradient) / pmax(1, sqrt(pmax(-curvature, 0)))
  if (any(!is.finite(c(gradient, curvature, scaled_score))) ||
      max(scaled_score) > 1e-4 ||
      any(curvature > 1e-4 * (1 + abs(value)) / (1 + parameter^2))) {
    stop(paste0("The weighted mixed model did not pass the likelihood ",
                "stationarity check."),
         call. = FALSE)
  }
  invisible(NULL)
}
