library(MRStdCRT)

with_gee_compatibility <- getFromNamespace("mrs_with_gee_compatibility", "MRStdCRT")
deprecated_component <- "passing a bare name as 'component' to model.extract()"

capture_warnings <- function(expr) {
  seen <- list()
  value <- withCallingHandlers(force(expr), warning = function(w) {
    seen[[length(seen) + 1L]] <<- w
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = seen)
}

no_warnings <- function(expr) {
  withCallingHandlers(force(expr), warning = function(w) {
    stop("Unexpected warning: ", conditionMessage(w), call. = FALSE)
  })
}

component_warning <- function(component) {
  warningCondition("Deprecated model-frame component syntax.",
    old = deprecated_component, new = paste0('the string "', component, '"'),
    call = call("model.extract", quote(mf), as.name(component)),
    class = "deprecatedWarning")
}

# Both extraction calls must continue without changing the expression's value.
for (component in c("id", "waves")) {
  result <- no_warnings(with_gee_compatibility({
    warning(component_warning(component))
    c(1, 2, 3)
  }))
  stopifnot(identical(result, c(1, 2, 3)))
}

# Similar messages, other components and numerical warnings remain visible.
other_warnings <- list(
  warningCondition("GEE solver did not converge.", call = quote(geese.fit())),
  simpleWarning(deprecated_component, call = quote(model.extract(mf, id))),
  warningCondition("A different argument is deprecated.", old = "other argument",
    call = quote(model.extract(mf, id)), class = "deprecatedWarning"),
  component_warning("weights"),
  warningCondition("Another function is deprecated.", old = deprecated_component,
    call = quote(other_function(mf, id)), class = "deprecatedWarning"),
  warningCondition("A literal argument is already in use.", old = deprecated_component,
    call = quote(model.extract(mf, "id")), class = "deprecatedWarning"),
  warningCondition("A different call signature.", old = deprecated_component,
    call = quote(model.extract(mf, id, extra = TRUE)), class = "deprecatedWarning"),
  warningCondition("No originating call.", old = deprecated_component,
    call = NULL, class = "deprecatedWarning")
)
for (w in other_warnings) {
  result <- capture_warnings(with_gee_compatibility({
    warning(w)
    17L
  }))
  stopifnot(identical(result$value, 17L), length(result$warnings) == 1L,
            identical(result$warnings[[1L]], w))
}

result <- capture_warnings(with_gee_compatibility({
  warning(component_warning("id"))
  warning(other_warnings[[1L]])
  23L
}))
stopifnot(identical(result$value, 23L), length(result$warnings) == 1L,
          identical(result$warnings[[1L]], other_warnings[[1L]]))
failure <- tryCatch(with_gee_compatibility(stop("GEE fitting failed.", call. = FALSE)),
                    error = conditionMessage)
stopifnot(identical(failure, "GEE fitting failed."))

# Compare actual geepack fits, retaining an independent record of its warnings.
set.seed(30619)
sizes <- 5:16
gee_id <- rep(seq_along(sizes), sizes)
data <- data.frame(treatment = rep(0:1, 6)[gee_id], x = rnorm(sum(sizes)))
data$response <- 3 + .4 * data$treatment + .6 * data$x +
  rnorm(length(sizes), sd = .4)[gee_id] + rnorm(sum(sizes))
unit_weights <- 1 / sizes[gee_id]

for (correlation in c("independence", "exchangeable")) {
  reference <- capture_warnings(geepack::geeglm(
    response ~ treatment + x, data = data, id = gee_id,
    family = gaussian(), weights = unit_weights, corstr = correlation))
  for (w in reference$warnings) {
    warning_call <- conditionCall(w)
    stopifnot(inherits(w, "deprecatedWarning"),
              identical(w$old, deprecated_component),
              is.call(warning_call), length(warning_call) == 3L,
              identical(warning_call[[1L]], quote(model.extract)),
              identical(warning_call[[3L]], quote(id)) ||
                identical(warning_call[[3L]], quote(waves)))
  }
  actual <- no_warnings(with_gee_compatibility(geepack::geeglm(
    response ~ treatment + x, data = data, id = gee_id,
    family = gaussian(), weights = unit_weights, corstr = correlation)))
  stopifnot(actual$geese$error == 0L, reference$value$geese$error == 0L,
    isTRUE(all.equal(coef(actual), coef(reference$value), tolerance = 1e-12)),
    isTRUE(all.equal(actual$geese$weights, unit_weights, tolerance = 0)),
    isTRUE(all.equal(actual$geese$weights, reference$value$geese$weights,
                     tolerance = 0)),
    isTRUE(all.equal(actual$geese$alpha, reference$value$geese$alpha,
                     tolerance = 1e-12)))
  for (arm in 0:1) {
    newdata <- transform(data, treatment = arm)
    stopifnot(isTRUE(all.equal(
      predict(actual, newdata = newdata, type = "response"),
      predict(reference$value, newdata = newdata, type = "response"),
      tolerance = 1e-12)))
  }
}

cat("GEE compatibility and warning propagation checks passed.\n")
