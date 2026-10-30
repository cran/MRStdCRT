#' Model-robust Standardization Estimators for the Cluster Randomized Trials
#'
#' This function performs cluster randomized trials (CRT) analysis using model-robust standardization estimators to estimate the cluster-average and individual-average treatment effect.
#' It handles different outcome mean models (GLM, LMM, GEE, GLMM) and supports continuous, binary, and count outcomes with options for different correlation structures and scales (risk difference, risk ratio and odds ratio).
#'
#' @param formula A formula with a single untransformed response column and an intercept. Supported terms are untransformed covariate main effects and two-way interactions between treatment and one covariate; each interacting covariate must also appear as a main effect. The treatment main effect is added automatically. For example, y ~ x + A:x and y ~ A * x are supported when trt = "A". Transformations, interactions between covariates, higher-order interactions, dot notation, no-intercept formulas, and term subtraction are not supported. Compute transformed covariates as separate data columns before specifying the formula.
#' @param data A data frame where categorical variables should already be converted to dummy variables. Cluster, treatment, outcome and covariates must occupy distinct columns.
#' @param cluster A string representing the column name of the cluster ID in the data frame. Cluster IDs must not be missing.
#' @param trt A string representing the column name of the treatment assignment per cluster (0=control, 1=treatment). Values must be numeric or logical 0/1, without missing values, and constant within each cluster.
#' @param trtprob A numeric vector of probabilities of assignment to treatment (A = 1), with one value per data row or per cluster. Values must be finite, strictly between 0 and 1, and constant within each cluster. Row-level values must follow the order of data. Named cluster-level values are matched by cluster ID, and their names must uniquely and exactly match all cluster IDs; unnamed values follow the order of first appearance of clusters. If NULL, the common probability is estimated as the proportion of clusters assigned to treatment and re-estimated in each jackknife sample. The default is rep(0.5, nrow(data)).
#' @param method A string specifying the outcome mean model. Possible values are:
#'     - 'GLM': generalized linear model on cluster-level means (binary/continuous outcome).
#'     - 'LMM': a Gaussian identity working model on individual-level observations; numeric binary and count outcomes can also be analyzed with this working model.
#'     - 'GEE': marginal models fitted by generalized estimating equations.
#'     - 'GLMM': generalized linear mixed model; Gaussian identity models are fitted by maximum likelihood as linear mixed models.
#' @param family A family object, defaulting to `gaussian(link = "identity")`.
#'   Common choices are Gaussian identity, `binomial(link = "logit")` for
#'   binary outcomes, and `poisson(link = "log")` for counts. LMM uses a
#'   Gaussian identity working model. GLMM supports these three family/link
#'   combinations. Unweighted GLM and GEE pass the family to their fitting
#'   routines; `gaussian(link = "logit")` is also an unweighted
#'   cluster-summary GLM working-model option for binary outcomes.
#'   See Details for the supported combinations under weighted fitting.
#' @param corstr A string specifying the GEE working correlation structure.
#'   Required for GEE; it can be omitted for other methods. Weighted GEE
#'   supports "independence" and "exchangeable".
#' @param scale A string specifying the risk measure of interest. Can be 'RD' (risk difference), 'RR' (relative risk), or 'OR' (odds ratio).
#' @param alpha A numeric value for the type-I error rate. Default is 0.05.
#'
#' @param model_weights Outcome-model fitting weights. The default, `"none"`,
#'   retains the existing unweighted procedure. `"inverse_cluster_size"`
#'   fits one weighted GEE, LMM, or GLMM working model and uses its
#'   predictions for both the cluster-average and individual-average MRS
#'   estimators. `"estimand_specific"` uses the weighted model for cATE and
#'   an unweighted model for iATE, with paired cluster-jackknife inference.
#'   Both nondefault options support GEE, LMM and GLMM; cluster-summary GLM
#'   supports only `"none"`. See Details.
#' @param inference_scale Inference scale. The default, `"original"`,
#'   retains confidence intervals and p-values on the original effect scale.
#'   For RR and OR, `"log"` uses a jackknife of the log-transformed ratios
#'   and exponentiates the confidence limits. Point estimates, reported
#'   original-scale standard errors, and the paired ICS test are unchanged.
#'   The log-scale standard errors are returned separately as `log_se`.
#'   The log option is not available for RD. See Details.
#'
#' @details
#' With `model_weights = "inverse_cluster_size"`, one weighted outcome model
#' supplies predictions for both estimands. With `"estimand_specific"`,
#' two models of the specified method and family are fitted to the same
#' data and formula: the inverse-cluster-size weighted model supplies cATE,
#' and the unweighted model supplies iATE. Cluster sizes are computed from
#' observed membership. Outcome values and `trtprob` are unchanged, and
#' cluster-size terms are not added to the formula.
#'
#' Weighted GEE uses `geepack::geeglm()` with individual fitting weights
#' \eqn{1/N_i}. Gaussian identity, binomial logit, and Poisson log are
#' supported with independence or exchangeable working correlation.
#'
#' Weighted LMM and GLMM use `WeMix::mix()` with one cluster random
#' intercept, conditional individual weights of 1, and cluster weights of
#' \eqn{1/N_i}. The criterion weights each integrated cluster log-likelihood
#' contribution by \eqn{1/N_i}; it does not weight individual conditional
#' likelihood contributions before integration. LMM uses a Gaussian
#' identity working model, including when numeric outcomes are binary or
#' counts. GLMM supports Gaussian identity, binomial logit, and Poisson log.
#' The Gaussian GLMM and LMM use the same weighted linear-model backend.
#' Additional WeMix centering is disabled. Full-data and jackknife fits
#' use `max_iteration = 100` and `nQuad = 13`. Gaussian fits use the
#' WeMix linear-model interface (`family = NULL`) and maximum likelihood.
#' The default unweighted LMM retains its original REML procedure.
#' Nonlinear WeMix models with a random-intercept variance near zero may
#' fail numerically. Unverifiable fits stop; the random intercept is not
#' removed, and no positive variance floor is imposed.
#'
#' Predictions exclude fitted random effects. Gaussian predictions use
#' the fixed-effects linear predictor. Logit GLMM predictions retain the
#' approximation \eqn{\operatorname{expit}\{X\widehat\beta /
#' \sqrt{1 + 3\widehat\tau^2/\pi^2}\}}, and Poisson GLMM predictions use
#' \eqn{\exp\{X\widehat\beta + \widehat\tau^2/2\}}, where
#' \eqn{\widehat\tau^2} is the fitted random-intercept variance.
#' GEE uses response-scale marginal predictions.
#'
#' Both MRS estimands retain the residual correction. The cluster-average
#' estimator gives equal weight to clusters; the individual-average
#' estimator weights clusters by their sizes. The `"none"` and
#' `"inverse_cluster_size"` options use one fitted model for both estimands.
#' Every delete-one-cluster sample refits the selected outcome model or models.
#' Jackknife variance is centered at the mean of the deletion estimates,
#' with \eqn{m-1} degrees of freedom. By default, inference is on the
#' original effect scale. The ICS test uses paired cATE-minus-iATE
#' deletion estimates and always remains on the original effect scale.
#'
#' With `model_weights = "estimand_specific"`, both models are refitted
#' after deleting the same cluster. The paired deletion contrast is
#' \eqn{D_{-i}=\widehat\theta_{C,-i}^{w}-\widehat\theta_{I,-i}^{u}},
#' where \eqn{w} and \eqn{u} denote weighted and unweighted fitting.
#' Its jackknife variance is
#' \eqn{(m-1)/m\sum_i(D_{-i}-\overline D_{(-)})^2}, retaining the
#' covariance between the estimates. The procedure requires two model fits
#' per full or deleted sample. Each component retains its existing fitting
#' conventions, including unweighted LMM REML and weighted LMM maximum
#' likelihood. The unweighted component also retains the existing
#' nonparametric fallback and warnings when its outcome-model fit fails.
#' Invalid selected contrasts stop the analysis with the component and
#' full-data or deletion context. No deletion is discarded. This option
#' does not guarantee greater efficiency than common fitting weights.
#'
#' With `inference_scale = "log"`, let
#' \eqn{z_{-i}=\log(\widehat\theta_{-i})}, where
#' \eqn{\widehat\theta_{-i}} is the RR or OR after deleting cluster
#' \eqn{i} and refitting the selected model. The log-scale standard error
#' is \eqn{\{(m-1)/m\sum_i(z_{-i}-\overline z_{(-)})^2\}^{1/2}}.
#' Confidence limits are
#' \eqn{\exp\{\log(\widehat\theta)\mathbin{\pm}
#' t_{m-1,1-\alpha/2}\widehat{\mathrm{SE}}_{\log}\}}.
#' The two-sided p-value tests a ratio of 1 using
#' \eqn{\log(\widehat\theta)/\widehat{\mathrm{SE}}_{\log}} and a
#' \eqn{t_{m-1}} distribution. This directly jackknifes the log ratios;
#' it does not divide the original-scale standard error by the estimate.
#'
#' Log inference requires valid arm-specific MRS means for each reported
#' estimand in the full data and every deletion. For `"estimand_specific"`,
#' these are the weighted cATE means and unweighted iATE means. OR requires
#' means strictly between 0 and 1. RR
#' requires finite, positive means; for binary outcomes (all full-data
#' values are 0/1), they must also be at most 1. This outcome classification
#' is retained in all deletion samples. Ratios and log-scale
#' jackknife standard errors must be finite and positive, and `alpha`
#' must be strictly between 0 and 1. Invalid estimates and confidence
#' limits outside the finite, positive numerical range stop the analysis.
#' Values are not truncated and deletions are not omitted. Positive
#' confidence limits do not guarantee improved small-sample coverage.
#'
#' Weighted fitting requires complete, finite outcome and covariate data.
#' Weighted binomial outcomes must be 0/1, and Poisson outcomes must be
#' nonnegative integers. Failed weighted fits or invalid predictions stop
#' the analysis and identify the full-data fit or the deleted cluster.
#' Weighted fitting is an additional working-model option; improved
#' efficiency or equality with g-computation is not guaranteed.
#' See the package vignette for examples and a specific GEE comparison.
#'
#' @references
#' Li F, Tong J, Fang X, Cheng C, Kahan BC, Wang B (2025). Model-Robust
#' Standardization in Cluster-Randomized Trials. Statistics in Medicine,
#' 44, e70270. \doi{10.1002/sim.70270}.
#'
#' Lee KM, Harhay MO, Li F (2026). Saturation in G: simple & robust causal
#' inference in cluster randomized trials with informative cluster sizes.
#' arXiv preprint. \doi{10.48550/arXiv.2608.28943}.
#'
#' Bailey P, Webb B, Kelley C, Nguyen T, Huo H (2023). WeMix: Weighted
#' Mixed-Effects Models Using Multilevel Pseudo Maximum Likelihood
#' Estimation. R package version 4.0.3. \doi{10.32614/CRAN.package.WeMix}.
#'
#' @md
#' @return A list with the following components:
#'   - `estimate`: A table of point estimates, original-scale standard errors,
#'     confidence limits, and p-values. With log inference, only confidence
#'     limits and p-values change; the standard-error column remains on the
#'     original effect scale.
#'   - `m`: Number of clusters.
#'   - `N`: A vector of observed cluster sizes.
#'   - `family`: The family used for the model.
#'   - `model`: The method used for the outcome mean model.
#'   - `model_weights`: The selected outcome-model fitting option.
#'   - `inference_scale`: The selected inference option.
#'   - `log_se`: A named numeric vector of log-scale jackknife standard errors
#'     for cATE and iATE when log inference is selected; otherwise `NULL`.
#'   - `ics`: A named numeric vector containing `statistic`, the original-scale
#'     paired ICS t statistic, and `p.value`, its two-sided p-value.
#'   - `alpha`: The specified type-I error rate.
#'   - `scale`: The requested effect measure.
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
#'
#' weighted_fit <- MRStdCRT_fit(
#'   PEGS ~ AGE + PEGS_bl, data = ppact,
#'   cluster = "CLUST", trt = "INTERVENTION",
#'   method = "GEE", family = gaussian(), corstr = "independence",
#'   scale = "RD", model_weights = "inverse_cluster_size"
#' )
#' weighted_fit$estimate
#'
#' estimand_specific_fit <- MRStdCRT_fit(
#'   PEGS ~ AGE + PEGS_bl, data = ppact,
#'   cluster = "CLUST", trt = "INTERVENTION",
#'   method = "GEE", family = gaussian(), corstr = "independence",
#'   scale = "RD", model_weights = "estimand_specific"
#' )
#' estimand_specific_fit$estimate
#' estimand_specific_fit$ics
#' }




MRStdCRT_fit <- function(formula, data, cluster, trt, trtprob=rep(0.5, nrow(data)), method, family = gaussian(link="identity"),
                         corstr, scale, alpha=0.05,
                         model_weights = c("none", "inverse_cluster_size",
                                           "estimand_specific"),
                         inference_scale = c("original", "log")){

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
  #   family: the family object for outcome                      #
  #           gaussian(link = "identity")                        #
  #           binomial(link = "logit")                           #
  #           poisson(link = "log").                             #
  #   corstr: correlation structure for GEE model                #
  #           "exchangeable","independence", etc.                #
  #   scale: risk differences ('RD'), relative risks ('RR'),     #
  #          and odds ratios ('OR').                             #
  #    alpha: type-I error rate.                                 #
  ################################################################

  model_weights <- match.arg(model_weights)
  inference_scale <- match.arg(inference_scale)
  log_inference <- inference_scale == "log"
  if (log_inference) {
    if (!is.character(scale) || length(scale) != 1L ||
        !scale %in% c("RR", "OR")) {
      stop('`inference_scale = "log"` is available only for RR and OR.',
           call. = FALSE)
    }
    if (!is.numeric(alpha) || is.complex(alpha) || !is.null(dim(alpha)) ||
        length(alpha) != 1L || !is.finite(alpha) ||
        alpha <= 0 || alpha >= 1) {
      stop("Log inference requires a finite `alpha` strictly between 0 and 1.",
           call. = FALSE)
    }
  }
  validate_mrs_model_weights(model_weights, method, family, corstr)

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


  point_error <- function(e, context) {
    if (model_weights != "none" || log_inference) {
      fitting <- switch(model_weights, inverse_cluster_size = "weighted ",
                        estimand_specific = "estimand-specific ", "")
      stop(context, " [", fitting, method, ", ", family$family, "(", family$link,
           ")]: ", conditionMessage(e), call. = FALSE)
    }
    stop(e)
  }
  binary_outcome <- log_inference &&
    all(data[[all.vars(formula)[1L]]] %in% c(0, 1))
  point_function <- if (model_weights == "estimand_specific") {
    function(formula, data, cluster, trt, trtprob, family, corstr, method,
             scale, model_weights) {
      mrs_estimand_specific_point(
        formula, data, cluster, trt, trtprob, family, corstr, method, scale,
        check_log = log_inference, binary_outcome = binary_outcome)
    }
  } else if (log_inference) {
    function(...) mrs_point_estimate(..., check_log = TRUE,
                                     binary_outcome = binary_outcome)
  } else {
    MRStdCRT_point
  }
  temp <- tryCatch(
    point_function(formula, data, cluster, trt, trtprob,
                    family, corstr, method, scale, model_weights),
    error = function(e) point_error(e, "Full-data fit"))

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
    point_est_jack[which(cluster_names==i),] <- tryCatch(
      point_function(formula, data_jack, cluster, trt, prob_jack,
                     family, corstr, method, scale, model_weights)[[3]],
      error = function(e) point_error(e, paste0("Jackknife refit deleting cluster ",
                                               sQuote(as.character(i)))))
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

  log_se <- NULL
  if (log_inference) {
    log_result <- mrs_log_inference(pes[1:2], point_est_jack[, 1:2, drop = FALSE],
                                     alpha)
    table[, "CI lower"] <- log_result$lower
    table[, "CI upper"] <- log_result$upper
    table[, "p-value"] <- log_result$p_value
    log_se <- log_result$se
  }


  #test statistic for NICS


  test_sta <- pes[3]/jackse[3]
  p_val <- min((1-pt(test_sta, df = m-1, ncp = 0)),pt(test_sta, df = m-1, ncp = 0))*2

  ics_test <- c(statistic = test_sta, p.value = p_val)

  fit_list <- list(
    estimate = table,
    m        = m,
    N        = temp[[2]]$N,
    family   = family,
    model    = method,
    ics      = ics_test,
    alpha    = alpha,
    scale    = scale,
    model_weights = model_weights,
    inference_scale = inference_scale,
    log_se   = log_se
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
#'     \item Fitting \code{method} and \code{family}, with the weighting
#'           option and the estimand-specific assignments when selected,
#'     \item Number of clusters; per-cluster sizes are available in \code{object$N},
#'     \item A four-column table (Estimate, SE, CI, p-value) with rownames
#'           \code{c-ATE} and \code{i-ATE}. The confidence level is
#'           \eqn{100(1-\alpha)\%}, using the \code{alpha} stored in the fit.
#'           SE is always on the original effect scale. With log inference,
#'           CI and p-value use the log scale, with confidence limits
#'           transformed back to the ratio scale; the log-scale SE is
#'           available separately in \code{object$log_se},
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
  if (identical(object$model_weights, "inverse_cluster_size")) {
    cat("  Fitting  : inverse-cluster-size weighted outcome model\n")
  } else if (identical(object$model_weights, "estimand_specific")) {
    cat("  Fitting  : cATE inverse-cluster-size weighted; iATE unweighted\n")
  }
  if (identical(object$inference_scale, "log")) {
    cat("  Inference: log scale for CI and p-value; SE shown on original scale\n")
  }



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



