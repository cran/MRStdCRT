#' Model-robust Standardization Estimators for the Cluster Randomized Trials
#'
#' This function performs cluster randomized trials (CRT) analysis using model-robust standardization estimators to estimate the cluster-average and individual-average treatment effect.
#' It handles different outcome mean models (GLM, LMM, GEE, GLMM) and supports both continuous, binary, and count outcomes with options for different correlation structures and scales (risk difference, risk ratio and odds ratio).
#'
#' @param formula A formula with a single untransformed response column and an intercept. Supported terms are untransformed covariate main effects and two-way interactions between treatment and one covariate; each interacting covariate must also appear as a main effect. The treatment main effect is added automatically. For example, y ~ x + A:x and y ~ A * x are supported when trt = "A". Transformations, interactions between covariates, higher-order interactions, dot notation, no-intercept formulas, and term subtraction are not supported. Compute transformed covariates as separate data columns before specifying the formula.
#' @param data A data frame where categorical variables should already be converted to dummy variables.
#' @param cluster A string representing the column name of the cluster ID in the data frame. Cluster IDs must not be missing.
#' @param trt A string representing the column name of the treatment assignment per cluster (0=control, 1=treatment). Values must be numeric or logical 0/1, without missing values, and constant within each cluster.
#' @param trtprob A numeric vector of probabilities of assignment to treatment (A = 1), with one value per data row or per cluster. Values must be finite, strictly between 0 and 1, and constant within each cluster. Row-level values must follow the order of data. Named cluster-level values are matched by cluster ID, and their names must uniquely and exactly match all cluster IDs; unnamed values follow the order of first appearance of clusters. If NULL, the common probability is estimated as the proportion of clusters assigned to treatment and re-estimated in each jackknife sample. The default is rep(0.5, nrow(data)).
#' @param method A string specifying the outcome mean model. Possible values are:
#'     - 'GLM': generalized linear model on cluster-level means (binary/continuous outcome).
#'     - 'LMM': linear mixed model on individual-level observations (continuous outcome).
#'     - 'GEE': marginal models fitted by generalized estimating equations.
#'     - 'GLMM': generalized linear mixed model; Gaussian identity models are fitted by maximum likelihood as linear mixed models.
#' @param family The link function for the outcome. Can be one of the following:
#'     - `gaussian(link = "identity")`: for continuous outcomes. Default is gaussian("identity").
#'     - `binomial(link = "logit")`: for binary outcomes.
#'     - `poisson(link = "log")`: for count outcomes.
#'     - `gaussian(link = "logit")`: for binary outcomes with logit link to model the genealized linear model.
#' @param corstr A string specifying the correlation structure for GEE models (e.g., "exchangeable", "independence").
#' @param scale A string specifying the risk measure of interest. Can be 'RD' (risk difference), 'RR' (relative risk), or 'OR' (odds ratio).
#' @param alpha A numeric value for the type-I error rate. Default is 0.05.
#'
#' @return A list with the following components:
#'   - `estimate`: A summary table of estimates.
#'   - `m`: Number of clusters.
#'   - `N`: Total number of observations per cluster.
#'   - `family`: The family used for the model.
#'   - `model`: The method used for the outcome mean model.
#' @importFrom stats gaussian binomial poisson qt pt as.formula formula model.matrix predict terms var glm
#' @importFrom dplyr group_by mutate ungroup filter first select summarise summarise_all
#' @importFrom geepack geeglm
#' @importFrom lme4 glmer VarCorr
#' @importFrom nlme lme
#' @importFrom rlang .data
#' @importFrom magrittr %>%
#' @importFrom lme4 fixef
#' @importFrom nlme fixef

#'
#' @export
#'
#' @examples
#' \donttest{
#' utils::data("ppact", package = "MRStdCRT")
#'
#' fit <- MRStdCRT_fit(
#'   formula = PEGS ~ AGE + FEMALE + comorbid + Dep_OR_Anx + pain_count + PEGS_bl +
#'     BL_benzo_flag + BL_avg_daily + satisfied_primary + n,
#'   data     = ppact,
#'   cluster  = "CLUST",
#'   trt      = "INTERVENTION",
#'   trtprob  = NULL,
#'   method   = "GEE",
#'   corstr   = "independence",
#'   scale    = "RR"
#' )
#' summary(fit)
#' }




MRStdCRT_fit <- function(formula, data, cluster, trt, trtprob=rep(0.5, nrow(data)), method, family = gaussian(link="identity"),
                         corstr, scale, alpha=0.05){

  ################################################################
  #                                                              #
  #   Input:                                                     #
  #   formula: formula of outcome mean model.                    #
  #   data: data frame, where the categorical variables          #
  #       should be already converted to dummy variables.        #
  #   cluster: a character of the variable name of the           #
  #            cluster id.                                       #
  #   trt: a character of the variable name of the treatment     #
  #        assignment per cluster.                               #
  #   trtprob: probabilities of assignment to treatment (A=1).   #
  #         If NULL, use the proportion of treated clusters.    #
  #   method: specifications of outcome mean models;             #
  #     potential values are:                                    #
  #       (1) 'GLM' (linear model on cluster-level means),      #
  #       (2) 'LMM' (linear mixed model on individual-level      #
  #                 observations),                               #
  #       (3) 'GLMM' (marginal models fitted by generalized      #
  #                   linear mixed model),                       #
  #       (4) 'GEE' (generalized estimating equations).          #
  #   family: the link function for outcome                      #
  #           gaussian(link = "identity")                        #
  #           binomial(link = "logit")                           #
  #           poisson(link = "log").                             #
  #   corstr: correlation structure for GEE model                #
  #           "exchangeable","independence", etc.                #
  #   scale: risk differences ('RD'), relative risks ('RR'),     #
  #          and odds ratios ('OR').                             #
  #    alpha: type-I error rate.                                 #
  ################################################################

  validate_mrs_cluster_data(data, cluster, trt)
  validate_mrs_formula(formula, trt)

  estimate_trtprob <- is.null(trtprob)
  if (estimate_trtprob) {
    cluster_trt <- data[[trt]][!duplicated(data[[cluster]])]
    trtprob <- rep(mean(cluster_trt == 1), nrow(data))
  } else {
    if (!is.numeric(trtprob) || is.complex(trtprob) || !is.null(dim(trtprob))) {
      stop("`trtprob` must be a numeric vector.", call. = FALSE)
    }
    # If user supplied probs, accept either row-level or cluster-level length.
    n_rows <- nrow(data)
    clus   <- data[[cluster]]
    uniq_c <- unique(clus)
    if (length(trtprob) == length(uniq_c)) {
      if (!is.null(names(trtprob))) {
        probability_names <- names(trtprob)
        if (anyNA(probability_names) || any(!nzchar(probability_names)) ||
            anyDuplicated(probability_names) ||
            !setequal(probability_names, as.character(uniq_c))) {
          stop("Named cluster-level `trtprob` must have unique names matching every cluster ID.",
               call. = FALSE)
        }
        # match by cluster name
        trtprob <- trtprob[as.character(clus)]
      } else {
        # match by position
        trtprob <- trtprob[match(clus, uniq_c)]
      }
    } else if (length(trtprob) != n_rows) {
      stop("`trtprob` must have length nrow(data) or number of clusters.")
    }
  }
  validate_mrs_probabilities(data, cluster, trtprob)


  temp <- MRStdCRT_point(formula, data, cluster, trt, trtprob,
                         family,
                         corstr, method, scale)

  data1 <- temp[[1]]
  data_clus <- temp[[2]]
  m <- nrow(data_clus)
  pes <- temp[[3]]
  cluster_names <- unique(data_clus$cluster)
  point_est_jack <- matrix(NA, nrow = m, ncol = 3)
  for (i in cluster_names){
    data_jack <- data %>% filter(.data[[cluster]] != i)
    data_jack <- droplevels(data_jack)
    prob_jack <- trtprob[which(data[[cluster]] != i)]
    if (estimate_trtprob) {
      cluster_trt_jack <- data_jack[[trt]][!duplicated(data_jack[[cluster]])]
      prob_jack <- rep(mean(cluster_trt_jack == 1), nrow(data_jack))
    }
    point_est_jack[which(cluster_names==i),] <- MRStdCRT_point(formula, data_jack, cluster, trt, prob_jack,
                                                               family,
                                                               corstr, method, scale)[[3]]
  }
  # Standard jackknife standard error estimation
  jackse <- sqrt(apply(point_est_jack, 2, var)*(m-1)^2/m)
  thres <- qt(p = 1-alpha/2, df = m-1)
  ciu <- pes+thres*jackse
  cil <- pes-thres*jackse
  table <- cbind(pes, jackse, cil, ciu)[-3,]
  rownames(table) <-  c("cATE",
                        "iATE")
  colnames(table) <- c("Estimate",
                       "Std. Error",
                       "CI lower",
                       "CI upper")
  table <- as.data.frame(table)

  null_value <- if (scale == "RD") 0 else 1
  tstat_est <- (table[,"Estimate"] - null_value) / table[,"Std. Error"]
  pval_est  <- 2 * pt(abs(tstat_est), df = m-1, lower.tail = FALSE)
  table[,"p-value"] <- pval_est


  #test statistic for NICS


  test_sta <- pes[3]/jackse[3]
  p_val <- min((1-pt(test_sta, df = m-1, ncp = 0)),pt(test_sta, df = m-1, ncp = 0))*2

  ics_test <- c(test_sta, p_val)

  fit_list <- list(
    estimate = table,
    m        = m,
    N        = temp[[2]]$N,
    family   = family,
    model    = method,
    ics      = ics_test,
    alpha    = alpha,
    scale    = scale
  )

  class(fit_list) <- "MRS_obj"


  return(fit_list)
}


#' Summarize a \code{MRS_obj} Fit
#'
#' Print a concise summary of a model-robust standardization CRT fit,
#' including the c-ATE and i-ATE estimates with SEs and CIs.
#'
#' @param object  An object of class \code{MRS_obj}, as returned by
#'                \code{MRStdCRT_fit()}.
#' @param ...     Additional arguments (currently ignored).
#'
#' @return Invisibly returns the original \code{MRS_obj} object,
#'         after printing:
#'   \itemize{
#'     \item Fitting \code{method} and \code{family},
#'     \item Number of clusters and cluster sizes,
#'     \item A four-column table (Estimate, SE, CI, p-value) with rownames
#'           \code{c-ATE} and \code{i-ATE}. The confidence level is
#'           \eqn{100(1-\alpha)\%}, using the \code{alpha} stored in the fit,
#'     \item The NICS test statistic and p-value.
#'   }
#'
#' @export
#' @method summary MRS_obj
summary.MRS_obj <- function(object,...) {
  stopifnot(inherits(object, "MRS_obj"))

  alpha <- if (!is.null(object$alpha)) object$alpha else 0.05
  ci_label <- paste0(100 * (1 - alpha), "% CI")

  cat("\nModel-robust Standardization\n")
  cat("=========================================\n")
  cat(sprintf("  Method   : %s\n", object$model))
  cat(sprintf("  Family   : %s (link = %s)\n",
              object$family$family,
              object$family$link))
  cat(sprintf("  Clusters : %d\n", object$m))
  scale_label <- switch(
    tolower(object$scale),
    "rd" = "Risk difference",
    "rr" = "Risk ratio",
    "or" = "Odds ratio",
    object$scale
  )
  cat(sprintf("  Scale    : %s\n", scale_label))



  tbl <- object$estimate
  rownames(tbl) <- c("c-ATE", "i-ATE")

  p <- tbl[,"p-value"]
  stars <- ifelse(p < 0.001, "***",
                  ifelse(p < 0.01,  "**",
                         ifelse(p < 0.05,  "*", "")))

  p_str <- ifelse(p < 1e-3, "<0.001", formatC(p, digits = 3, format = "f"))

  disp <- data.frame(
    Estimate     = formatC(tbl[,"Estimate"],     digits = 3, format = "f"),
    `Std. Error` = formatC(tbl[,"Std. Error"],   digits = 3, format = "f"),
    CI           = paste0(
      "(",
      formatC(tbl[,"CI lower"], digits = 3, format = "f"),
      ", ",
      formatC(tbl[,"CI upper"], digits = 3, format = "f"),
      ")"
    ),
    `p-value`    = paste0(p_str, stars),
    row.names    = rownames(tbl),
    check.names  = FALSE,
    stringsAsFactors = FALSE
  )

  names(disp)[3L] <- ci_label

  cat("\nEstimates:\n")
  print(disp)

  cat("\nTest for no informative cluster size:\n")
  cat(sprintf("  Statistic: %.4f\n", object$ics[1]))

  p_ics <- object$ics[2]
  stars_ics <- ifelse(p_ics < 0.001, "***",
                      ifelse(p_ics < 0.01,  "**",
                             ifelse(p_ics < 0.05,  "*", "")))
  p_ics_str <- ifelse(p_ics < 1e-3, "<0.001",
                      formatC(p_ics, digits = 4, format = "f"))

  cat(sprintf("  p-value  : %s%s\n\n", p_ics_str, stars_ics))
  #cat(sprintf("  DF       : %d\n", object$m-1))

  invisible(object)
}

if (getRversion() >= "2.15.1") {
  utils::globalVariables(c(
    "first_trt", "prob_A_1", "prob_A_0", "eta0", "eta1",
    "cluster", "A", "Y", "N"
  ))
}



