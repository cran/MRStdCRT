validate_mrs_log_means <- function(means, scale, binary_outcome) {
  valid <- is.finite(means) & means > 0
  if (scale == "OR") {
    valid <- valid & means < 1
    requirement <- "strictly between 0 and 1"
  } else if (binary_outcome) {
    valid <- valid & means <= 1
    requirement <- "strictly positive and at most 1 for binary outcomes"
  } else {
    requirement <- "finite and strictly positive"
  }
  if (any(!valid)) {
    invalid <- which(!valid, arr.ind = TRUE)
    labels <- paste(rownames(means)[invalid[, 1L]],
                    colnames(means)[invalid[, 2L]], "arm")
    stop("Log ", scale, " inference requires MRS arm means ", requirement,
         "; invalid ", paste(labels, collapse = ", "), ".",
         call. = FALSE)
  }
  invisible(NULL)
}

mrs_log_inference <- function(point, deleted, alpha) {
  if (any(!is.finite(point)) || any(point <= 0) ||
      any(!is.finite(deleted)) || any(deleted <= 0)) {
    stop("Log inference requires finite, strictly positive full-data and deleted-cluster ratios.",
         call. = FALSE)
  }
  m <- nrow(deleted)
  log_deleted <- log(deleted)
  centered <- sweep(log_deleted, 2L, colMeans(log_deleted))
  log_se <- sqrt((m - 1) / m * colSums(centered^2))
  if (any(!is.finite(log_se)) || any(log_se <= 0)) {
    stop("Log inference requires finite, strictly positive jackknife standard errors.",
         call. = FALSE)
  }
  log_point <- log(point)
  critical <- stats::qt(1 - alpha / 2, df = m - 1)
  lower <- exp(log_point - critical * log_se)
  upper <- exp(log_point + critical * log_se)
  if (any(!is.finite(c(lower, upper))) || any(c(lower, upper) <= 0)) {
    stop("Log-scale confidence limits cannot be represented as finite, strictly positive numbers.",
         call. = FALSE)
  }
  list(se = stats::setNames(log_se, c("cATE", "iATE")),
       lower = lower, upper = upper,
       p_value = 2 * stats::pt(abs(log_point / log_se), df = m - 1,
                              lower.tail = FALSE))
}
