mrs_estimand_specific_point <- function(formula, data, cluster, trt, trtprob,
                                        family, corstr, method, scale,
                                        check_log = FALSE,
                                        binary_outcome = NULL) {
  component <- function(weights, estimand) {
    tryCatch({
      result <- mrs_point_estimate(
        formula, data, cluster, trt, trtprob, family, corstr, method, scale,
        model_weights = weights, check_log = check_log,
        binary_outcome = binary_outcome, estimands = estimand)
      index <- if (estimand == "cATE") 1L else 2L
      if (!is.finite(result[[3L]][index])) {
        stop("The selected MRS contrast is not finite on the requested scale.",
             call. = FALSE)
      }
      result
    }, error = function(e) {
      stop(estimand, " component (", weights, "): ", conditionMessage(e),
           call. = FALSE)
    })
  }
  weighted <- component("inverse_cluster_size", "cATE")
  unweighted <- component("none", "iATE")
  for (column in c("cluster", "N", "A", "prob", "Y")) {
    if (!identical(weighted[[2L]][[column]], unweighted[[2L]][[column]])) {
      stop("The two outcome-model fits do not have matching cluster summaries.",
           call. = FALSE)
    }
  }
  cate <- weighted[[3L]][1L]
  iate <- unweighted[[3L]][2L]
  difference <- cate - iate
  if (!is.finite(difference)) {
    stop("The paired cATE-minus-iATE contrast is not finite.", call. = FALSE)
  }
  list(weighted[[1L]], weighted[[2L]], c(cate, iate, difference))
}
