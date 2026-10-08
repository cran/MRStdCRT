validate_mrs_cluster_data <- function(data, cluster, trt) {
  if (!is.data.frame(data) || nrow(data) == 0L) {
    stop("`data` must be a non-empty data frame.", call. = FALSE)
  }
  for (argument in c("cluster", "trt")) {
    column <- if (argument == "cluster") cluster else trt
    if (!is.character(column) || length(column) != 1L ||
        is.na(column) || !nzchar(column) || !column %in% names(data)) {
      stop("`", argument, "` must name one column in `data`.", call. = FALSE)
    }
  }

  cluster_id <- data[[cluster]]
  if (!is.atomic(cluster_id) || !is.null(dim(cluster_id)) || anyNA(cluster_id)) {
    stop("Cluster IDs must be a vector without missing values.", call. = FALSE)
  }
  treatment <- data[[trt]]
  if (!(is.numeric(treatment) || is.logical(treatment)) ||
      is.complex(treatment) || !is.null(dim(treatment)) ||
      anyNA(treatment) || any(!treatment %in% c(0, 1))) {
    stop("`trt` must contain only numeric or logical 0/1 values without missing values.",
         call. = FALSE)
  }
  if (any(treatment != treatment[match(cluster_id, cluster_id)])) {
    stop("`trt` must be constant within each cluster.", call. = FALSE)
  }
  invisible(TRUE)
}

validate_mrs_probabilities <- function(data, cluster, trtprob) {
  if (!is.numeric(trtprob) || is.complex(trtprob) || !is.null(dim(trtprob)) ||
      length(trtprob) != nrow(data)) {
    stop("`trtprob` must be a numeric vector with one value per data row after matching clusters.",
         call. = FALSE)
  }
  if (any(!is.finite(trtprob)) || any(trtprob <= 0 | trtprob >= 1)) {
    stop("All `trtprob` values must be finite and strictly between 0 and 1.",
         call. = FALSE)
  }
  cluster_id <- data[[cluster]]
  if (any(trtprob != trtprob[match(cluster_id, cluster_id)])) {
    stop("`trtprob` must be constant within each cluster.", call. = FALSE)
  }
  invisible(TRUE)
}
