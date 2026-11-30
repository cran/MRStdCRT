validate_mrs_model_weights <- function(model_weights, method, family, corstr) {
  if (model_weights == "none") return(invisible(NULL))
  if (!is.character(method) || length(method) != 1L ||
      !method %in% c("GEE", "LMM", "GLMM")) {
    stop('`model_weights = "', model_weights,
         '"` supports GEE, LMM and GLMM, not cluster-summary GLM.',
         call. = FALSE)
  }
  allowed <- inherits(family, "family") &&
    ((identical(family$family, "gaussian") && identical(family$link, "identity")) ||
     (identical(family$family, "binomial") && identical(family$link, "logit")) ||
     (identical(family$family, "poisson") && identical(family$link, "log")))
  if (!allowed || (method == "LMM" && family$family != "gaussian")) {
    stop('Weighted LMM requires gaussian("identity"); weighted GEE/GLMM support gaussian("identity"), binomial("logit") and poisson("log").',
         call. = FALSE)
  }
  if (method == "GEE" &&
      (!is.character(corstr) || length(corstr) != 1L ||
       !corstr %in% c("independence", "exchangeable"))) {
    stop('Weighted GEE requires corstr = "independence" or "exchangeable".',
         call. = FALSE)
  }
  invisible(NULL)
}

validate_mrs_weighted_data <- function(data, outcome, covariates, family) {
  valid <- vapply(data[unique(c(outcome, covariates))], function(x) {
    (is.numeric(x) || is.logical(x)) && !is.complex(x) &&
      is.null(dim(x)) && all(is.finite(x))
  }, logical(1))
  if (any(!valid)) {
    stop("Weighted fitting requires complete, finite numeric outcome and covariate columns: ",
         paste(names(valid)[!valid], collapse = ", "), ".", call. = FALSE)
  }
  y <- data[[outcome]]
  if (family$family == "binomial" && any(!y %in% c(0, 1))) {
    stop("Weighted binomial models require the original outcome to be 0 or 1.",
         call. = FALSE)
  }
  if (family$family == "poisson" && any(y < 0 | y != floor(y))) {
    stop("Weighted Poisson models require non-negative integer outcomes.",
         call. = FALSE)
  }
  invisible(NULL)
}

mrs_weighted_gee_predictions <- function(formula, data, family, corstr) {
  gee_id <- match(data$cluster, unique(data$cluster))
  observation_weights <- 1 / data$N
  environment(formula) <- environment()
  model <- withCallingHandlers(
    mrs_with_gee_compatibility(geepack::geeglm(
      formula, data = data, id = gee_id, family = family,
      corstr = corstr, weights = observation_weights,
      na.action = stats::na.fail)),
    warning = function(w) {
      # The binomial initializer treats fractional sampling weights as counts.
      if (family$family == "binomial" &&
          identical(conditionMessage(w),
                    gettextf("non-integer #successes in a %s glm!", "binomial",
                             domain = "R-stats"))) {
        invokeRestart("muffleWarning")
      } else {
        stop("GEE backend warning: ", conditionMessage(w), call. = FALSE)
      }
    })
  if (length(model$geese$error) != 1L || is.na(model$geese$error) ||
      model$geese$error != 0L) {
    stop("The weighted GEE solver did not converge (error code ",
         paste(model$geese$error, collapse = ", "), ").", call. = FALSE)
  }
  if (!length(stats::coef(model)) || any(!is.finite(stats::coef(model))) ||
      any(!is.finite(c(model$geese$alpha, model$geese$gamma))) ||
      any(model$geese$gamma <= 0)) {
    stop("Invalid weighted GEE coefficients or working covariance parameters.",
         call. = FALSE)
  }
  if (length(model$fitted.values) != nrow(data) ||
      length(model$geese$id) != nrow(data) ||
      any(!is.finite(model$fitted.values)) ||
      !isTRUE(all.equal(as.numeric(model$geese$weights), observation_weights,
                        tolerance = 0))) {
    stop("The fitted GEE rows or weights do not match the analysis data.",
         call. = FALSE)
  }
  if (corstr == "exchangeable") {
    rho <- model$geese$alpha
    if (length(rho) != 1L || rho >= 1 || any(1 + (data$N - 1) * rho <= 0)) {
      stop("The fitted exchangeable working correlation is not positive definite.",
           call. = FALSE)
    }
  }
  predict_arm <- function(a) {
    newdata <- data
    newdata$A <- a
    withCallingHandlers(stats::predict(model, newdata = newdata, type = "response"),
      warning = function(w) stop("GEE prediction warning: ", conditionMessage(w),
                                 call. = FALSE))
  }
  predictions <- cbind(eta1 = predict_arm(1), eta0 = predict_arm(0))
  attr(predictions, "coefficients") <- stats::coef(model)
  attr(predictions, "working_correlation") <- model$geese$alpha
  predictions
}

mrs_weighted_predictions <- function(formula, data, family, method, corstr) {
  predictions <- if (method == "GEE") {
    mrs_weighted_gee_predictions(formula, data, family, corstr)
  } else {
    mrs_weighted_mixed_predictions(formula, data, family)
  }
  if (!is.numeric(predictions) ||
      !identical(dim(predictions), c(nrow(data), 2L)) ||
      any(!is.finite(predictions))) {
    stop("Weighted-model predictions must contain two finite values per data row.",
         call. = FALSE)
  }
  predictions <- data.frame(cluster = data$cluster,
                            eta1 = predictions[, 1L], eta0 = predictions[, 2L])
  as.data.frame(dplyr::summarise(dplyr::group_by(predictions, .data$cluster),
    eta1 = mean(.data$eta1), eta0 = mean(.data$eta0), .groups = "drop"))
}
