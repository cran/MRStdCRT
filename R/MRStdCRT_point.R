validate_mrs_formula <- function(formula, trt) {
  if (!inherits(formula, "formula") || length(formula) != 3L) {
    stop("`formula` must be a two-sided formula.", call. = FALSE)
  }
  if (!is.symbol(formula[[2L]]) || identical(formula[[2L]], as.name("."))) {
    stop("The outcome in `formula` must be a single column name without transformations.",
         call. = FALSE)
  }

  supported_rhs <- function(expr) {
    if (is.symbol(expr)) {
      return(!identical(expr, as.name(".")))
    }
    if (is.numeric(expr)) {
      return(length(expr) == 1L && isTRUE(expr == 1))
    }
    if (!is.call(expr) || !is.symbol(expr[[1L]])) {
      return(FALSE)
    }
    operator <- as.character(expr[[1L]])
    if (operator == "(" && length(expr) == 2L) {
      return(supported_rhs(expr[[2L]]))
    }
    if (operator == "+" && length(expr) == 2L) {
      return(supported_rhs(expr[[2L]]))
    }
    if (operator %in% c("+", "*", ":") && length(expr) == 3L) {
      return(supported_rhs(expr[[2L]]) && supported_rhs(expr[[3L]]))
    }
    FALSE
  }

  if (!supported_rhs(formula[[3L]])) {
    stop(paste0(
      "Unsupported `formula`: use column names, main effects, and two-way ",
      "treatment-by-covariate interactions. Transformations, '.', term removal, ",
      "and formulas without an intercept are not supported."
    ), call. = FALSE)
  }

  outcome <- as.character(formula[[2L]])
  rhs_vars <- all.vars(formula[[3L]])
  if (outcome %in% rhs_vars) {
    stop("The outcome column cannot also appear on the right-hand side of `formula`.",
         call. = FALSE)
  }
  rhs_syms <- setdiff(rhs_vars, trt)
  rhs_terms <- stats::terms(formula)
  factors <- attr(rhs_terms, "factors")
  int_partners <- character(0)

  if (length(factors) > 0L) {
    variable_names <- vapply(as.list(attr(rhs_terms, "variables"))[-1L],
                             as.character, character(1))
    present <- factors > 0
    term_sizes <- colSums(present)
    main_effects <- variable_names[rowSums(present[, term_sizes == 1L, drop = FALSE]) > 0L]
    for (j in which(term_sizes > 1L)) {
      members <- variable_names[present[, j]]
      if (length(members) != 2L || !trt %in% members) {
        stop("Only two-way treatment-by-covariate interactions are supported in `formula`.",
             call. = FALSE)
      }
      partner <- setdiff(members, trt)
      if (!partner %in% main_effects) {
        stop("Each treatment-by-covariate interaction in `formula` must include the covariate main effect.",
             call. = FALSE)
      }
      int_partners <- c(int_partners, partner)
    }
  }

  list(outcome = outcome, rhs_syms = rhs_syms,
       int_partners = unique(int_partners))
}


#' Model-robust standardization in CRT Point Estimate
#'
#' Internal point-estimation helper used by [MRStdCRT_fit()].
#'
#' @param data A data frame where categorical variables should already be converted to dummy variables.
#' @param cluster A string representing the column name of the cluster ID in the data frame. Cluster IDs must not be missing.
#' @param formula A formula with a single untransformed response column and an intercept. Supported terms are untransformed covariate main effects and two-way interactions between treatment and one covariate; each interacting covariate must also appear as a main effect. The treatment main effect is added automatically. For example, y ~ x + A:x and y ~ A * x are supported when trt = "A". Transformations, interactions between covariates, higher-order interactions, dot notation, no-intercept formulas, and term subtraction are not supported. Compute transformed covariates as separate data columns before specifying the formula.
#' @param trt A string representing the column name of the treatment assignment per cluster (0=control, 1=treatment). Values must be numeric or logical 0/1, without missing values, and constant within each cluster.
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
#' @param method A string specifying the outcome mean model. Possible values are:
#'     - 'GLM': Generalized linear model on cluster-level means (continuous/binary outcome).
#'     - 'LMM': a Gaussian identity working model on individual-level observations; numeric binary and count outcomes can also be analyzed with this working model.
#'     - 'GEE': marginal models fitted by generalized estimating equations.
#'     - 'GLMM': generalized linear mixed model.
#' @param trtprob A numeric vector of probabilities of assignment to treatment (A = 1), with one value per individual in the same row order as data. Values must be finite, strictly between 0 and 1, and constant within each cluster.
#' @param scale A string specifying the risk measure of interest. Can be 'RD' (risk difference), 'RR' (relative risk), or 'OR' (odds ratio).
#' @param model_weights Outcome-model fitting weights. The default, `"none"`,
#'   retains the existing unweighted procedure. `"inverse_cluster_size"`
#'   fits one weighted GEE, LMM, or GLMM working model and uses its
#'   predictions for both the cluster-average and individual-average MRS
#'   estimators. Cluster-summary GLM does not support this option. See Details.
#'
#' @details
#' Uses the outcome-model fitting, marginal prediction, and MRS aggregation
#' procedures described in [MRStdCRT_fit()]. The same selected fitted
#' model supplies predictions for both estimands. The weighted option
#' changes fitting weights and retains the MRS residual correction.
#' @seealso [MRStdCRT_fit()]
#'
#' @md
#' @noRd
#' @return A list with the following components:
#'   - `data1`: A data frame containing all individual-level observations.
#'   - `data_clus`: A data frame containing all cluster-level summaries.
#'   - `c(cate,iate,test_NICS)`: A vector containing: (i) cate: point estimate for cluster-average treatment effect;
#'                               (ii) iate: point estimate for individual-average treatment effect; (iii) test_NICS: the unstandardized cate-minus-iate contrast used for the ICS test.
#' @importFrom stats gaussian binomial poisson qt pt as.formula update formula model.matrix predict terms var setNames
#' @importFrom dplyr group_by ungroup mutate select summarise across all_of everything n rename arrange tibble cur_column
#' @importFrom geepack geeglm
#' @importFrom lme4 glmer VarCorr fixef
#' @importFrom nlme lme
#' @importFrom magrittr %>%
#' @importFrom rlang .data


MRStdCRT_point <- function(formula, data, cluster, trt, trtprob,
                           family=gaussian(link="identity"),
                           corstr, method="GLM", scale,
                           model_weights = c("none", "inverse_cluster_size")){
  mrs_point_estimate(formula, data, cluster, trt, trtprob, family, corstr,
                     method, scale, model_weights)
}

mrs_point_estimate <- function(formula, data, cluster, trt, trtprob,
                           family=gaussian(link="identity"),
                           corstr, method="GLM", scale,
                           model_weights = c("none", "inverse_cluster_size"),
                           check_log = FALSE, binary_outcome = NULL,
                           estimands = c("cATE", "iATE")){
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
  #   trtprob: treatment probabilities, one per data row.         #
  #         Values follow the input data row order.              #
  #   method: specifications of outcome mean models;             #
  #     potential values are:                                    #
  #       (1) 'GLM' (linear model on cluster-level means),       #
  #       (2) 'LMM' (linear mixed model on individual-level      #
  #                 observations),                               #
  #       (3) 'GLMM' (marginal models fitted by generalized      #
  #                   linear mixed model),                       #
  #       (4) 'GEE' (generalized estimating equations).          #
  #   family: the family object for outcome                      #
  #           gaussian(link = "identity")                        #
  #           binomial(link = "logit")                           #
  #           poisson(link = "log")                              #
  #   corstr: correlation structure for GEE model                #
  #           "exchangeable","independence", etc.                #
  #   scale: risk differences ('RD'), relative risks ('RR'),     #
  #          and odds ratios ('OR').                             #
  #                                                              #
  ################################################################

  # Calculate both MRS point estimates and their unstandardized difference.
  # MRStdCRT_fit() supplies jackknife inference.

  # Validate inputs

  model_weights <- match.arg(model_weights)
  validate_mrs_model_weights(model_weights, method, family, corstr)
  weighted_model <- model_weights == "inverse_cluster_size"

  tryCatch({
    stopifnot(is.data.frame(data))
  }, error = function(e) {
    stop("Error: The provided object is not of class 'data.frame'.")
  })

  tryCatch({
    stopifnot(inherits(family, "family"))
  }, error = function(e) {
    stop("Error: The provided family is not a 'family' object.")
  })

  validate_mrs_cluster_data(data, cluster, trt)
  validate_mrs_probabilities(data, cluster, trtprob)

  if (method == "GLMM") {
    fam <- family$family
    lnk <- family$link

    is_allowed <-
      (fam == "gaussian"  && lnk == "identity") ||
      (fam == "binomial"  && lnk == "logit")   ||
      (fam == "poisson"   && lnk == "log")

    if (!is_allowed) {
      stop(
        "`family` for method = \"GLMM\" must be one of:\n",
        "  - gaussian(link = \"identity\")\n",
        "  - binomial(link = \"logit\")\n",
        "  - poisson(link = \"log\")\n",
        "You supplied: ", fam, "(link = \"", lnk, "\")",
        call. = FALSE
      )
    }
  }


  formula_info <- validate_mrs_formula(formula, trt)
  outcome <- formula_info$outcome
  rhs_syms <- formula_info$rhs_syms
  int_partners <- formula_info$int_partners

  # following columns need to be checked
  columns_to_check <- c(outcome, rhs_syms, cluster, trt)

  missing_columns <- setdiff(columns_to_check, colnames(data))
  if (length(missing_columns) > 0) {
    stop(paste("Error: The column(s)", paste(missing_columns, collapse = ", "), "do not exist in the data."))
  }

  if (weighted_model) {
    validate_mrs_weighted_data(data, outcome, rhs_syms, family)
  }
  if (anyDuplicated(c(cluster, trt, outcome, rhs_syms))) {
    stop("Cluster, treatment, outcome and model covariates must have distinct column roles.",
         call. = FALSE)
  }
  data1 <- data %>%
    dplyr::select(dplyr::all_of(c(cluster, trt, outcome, rhs_syms)))
  names(data1) <- c("cluster", "A", "Y",
                    if (length(rhs_syms)) paste0("X", seq_along(rhs_syms)))
  data1$A <- as.numeric(data1$A)
  if (is.factor(data1$cluster)) data1$cluster <- droplevels(data1$cluster)

  data1$prob <- trtprob
  data1 <- dplyr::arrange(data1, cluster)

  if (length(rhs_syms) > 0) {
    adj_cov_names <- paste0("X", seq_along(rhs_syms))
    map_old2new <- stats::setNames(adj_cov_names, rhs_syms)
  } else {
    adj_cov_names <- NULL
    map_old2new   <- character(0)
  }

  data1 <- data1 %>% dplyr::group_by(cluster) %>% dplyr::mutate(N = dplyr::n()) %>% dplyr::ungroup()

  data_clus <- as.data.frame(data1 %>% dplyr::group_by(cluster) %>% dplyr::summarise(dplyr::across(dplyr::everything(), mean)))

  cluster_vars <- adj_cov_names[sapply(adj_cov_names, function(nm) {
    all(tapply(data1[[nm]], data1$cluster, function(v) length(unique(v[!is.na(v)])) == 1))
  })]
  ind_cov_names <- setdiff(adj_cov_names, cluster_vars)

  if (length(ind_cov_names) > 0) {
    data1 <- data1 %>%
      dplyr::group_by(cluster) %>%
      dplyr::mutate(dplyr::across(dplyr::all_of(ind_cov_names), ~ mean(.x), .names = "{.col}b")) %>%
      dplyr::mutate(dplyr::across(dplyr::all_of(ind_cov_names), ~ .x - get(paste0(cur_column(), "b")), .names = "{.col}c")) %>%
      dplyr::ungroup()
  }

  partners_new <- unname(map_old2new[int_partners])
  partners_new <- partners_new[!is.na(partners_new)]

  main_terms_i <- c(
    "A",
    if (length(ind_cov_names) > 0) paste0(ind_cov_names, "c"),
    if (length(ind_cov_names) > 0) paste0(ind_cov_names, "b"),
    if (length(cluster_vars)    > 0) cluster_vars
  )


  ## interaction terms
  ia_terms_i <- character(0)
  if (length(partners_new) > 0) {
    ia_terms_i <- c(
      if (length(intersect(partners_new, ind_cov_names)) > 0)
        c(paste0("A:", intersect(partners_new, ind_cov_names), "c"),
          paste0("A:", intersect(partners_new, ind_cov_names), "b")),
      if (length(intersect(partners_new, cluster_vars)) > 0)
        paste0("A:", intersect(partners_new, cluster_vars))
    )
  }
  formulai <- stats::as.formula(
    paste("Y ~", paste(c(main_terms_i, ia_terms_i), collapse = " + "))
  )

  main_terms_c <- c(
    "A",
    if (length(ind_cov_names) > 0) ind_cov_names,
    if (length(cluster_vars)  > 0) cluster_vars
  )

  ia_terms_c <- character(0)
  if (length(partners_new) > 0) {
    ia_terms_c <- paste0("A:", partners_new)
  }
  formulac <- stats::as.formula(
    paste("Y ~", paste(c(main_terms_c, ia_terms_c), collapse = " + "))
  )


  # Clean up extra "+" signs
  #formulac <- gsub("\\s+\\+\\s+$", "", formulac)  # Remove trailing "+" if present
  #formulac <- gsub("^\\s+", "", formulac)  # Remove leading spaces


  ## check the method is consistent with family
  #if (method %in% c("LM", "LMM")) {
  #  if (family$family != "gaussian" && family$link != "identity") {
  #    stop("Use 'LM' or 'LMM' with 'identity' link for continuous outcomes")
  #  }
  #}

  ## Fit model
  if (weighted_model) {
    eta <- mrs_weighted_predictions(formulai, data1, family, method, corstr)
    if (!identical(eta$cluster, data_clus$cluster)) {
      stop("Weighted-model predictions do not match the cluster summary order.",
           call. = FALSE)
    }
  } else {
  model <- switch(method,
                  "GLM" = try(stats::glm(formulac, data = data_clus,family=family), silent = T),
                  "LMM" = try(nlme::lme(as.formula(formulai), random = ~ 1 | cluster, data = data1), silent = T),
                  "GEE" = try(mrs_with_gee_compatibility(geepack::geeglm(as.formula(formulai), id = match(cluster, unique(cluster)), data = data1, corstr = corstr,family=family)), silent=T),
                  "GLMM" = try({
                    formula_re <- stats::update(formulai, . ~ . + (1 | cluster))
                    if (family$family == "gaussian" && family$link == "identity") {
                      lme4::lmer(formula_re, data = data1, REML = FALSE)
                    } else {
                      lme4::glmer(formula_re, data = data1, family = family)
                    }
                  }, silent = TRUE),
                  stop("Invalid method specified.")
  )


  if (inherits(model, "try-error")) {
    warning(
      "All-0 or all-1 clusters yield infinite logit with gaussian(link='logit')."
    )
    warning(
      "Proceed with non-parametric estimators"
    )
    eta <- data_clus %>%
      dplyr::select(cluster) %>%
      dplyr::mutate(eta1 = 0, eta0 = 0) %>%
      dplyr::group_by(cluster) %>%
      as.data.frame()


  }else{
    if (method == "GLM"){
      # eta: vector containing the predicted outcome in two arms
      eta <- data_clus %>% dplyr::mutate(eta1= stats::predict(model, newdata = dplyr::mutate(data_clus, A = 1), type = "response")) %>%
        dplyr::mutate(eta0 = stats::predict(model, newdata = dplyr::mutate(data_clus, A = 0), type = "response")) %>%
        dplyr::select(cluster, eta1, eta0) %>%
        dplyr::group_by(cluster) %>%
        as.data.frame()
    } else if (method == "LMM") {
      # level = 0: use fixed effects
      nd1 <- data1; nd1$A <- 1
      nd0 <- data1; nd0$A <- 0

      # fixed effects coefficient
      beta <- lme4::fixef(model)

      # design matrix
      mm1 <- model.matrix(formulai, data = nd1)
      mm0 <- model.matrix(formulai, data = nd0)

      p1 <- as.numeric(mm1 %*% beta)
      p0 <- as.numeric(mm0 %*% beta)

      eta <- dplyr::tibble(cluster = data1$cluster, eta1 = p1, eta0 = p0) %>%
        dplyr::group_by(cluster) %>%
        dplyr::summarise(eta1 = mean(eta1), eta0 = mean(eta0), .groups = "drop")


    } else if (method == "GEE") {
      eta <- data1 |>
        dplyr::mutate(
          eta1 = stats::predict(model, newdata = dplyr::mutate(data1, A = 1), type = "response"),
          eta0 = stats::predict(model, newdata = dplyr::mutate(data1, A = 0), type = "response")
        ) |>
        dplyr::select(cluster, eta1, eta0) |>
        dplyr::group_by(cluster) |>
        dplyr::summarise(eta1 = mean(eta1), eta0 = mean(eta0), .groups = "drop") |>
        as.data.frame()
    } else if (method == "GLMM") {
      #pred1 <- as.matrix(cbind(rep(1,nrow(data1)),rep(1,nrow(data1)),data1[,c(grep("^X\\d+c$", names(data1)), grep("^X\\d+b$", names(data1)), grep("^H\\d+$", names(data1)))]))%*%as.vector(lme4::fixef(model))
      #pred0 <- as.matrix(cbind(rep(1,nrow(data1)),rep(0,nrow(data1)),data1[,c(grep("^X\\d+c$", names(data1)), grep("^X\\d+b$", names(data1)), grep("^H\\d+$", names(data1)))]))%*%as.vector(lme4::fixef(model))
      pred1 <- predict(model, newdata = transform(data1, A = 1), re.form = NA, type = "link")
      pred0 <- predict(model, newdata = transform(data1, A = 0), re.form = NA, type = "link")

      if (family$link == "identity") {
        eta <- dplyr::tibble(cluster = data1$cluster, eta1 = pred1, eta0 = pred0) %>%
          dplyr::group_by(cluster) %>%
          dplyr::summarise(eta1 = mean(eta1), eta0 = mean(eta0), .groups = "drop") %>%
          as.data.frame()
      } else if(family$link=="logit"){
        # Pi: mathematical constant
        Pi <- 3.141592653589793
        eta <- data1 %>%
          dplyr::mutate(
            eta1 = exp(pred1 / sqrt(3 * as.numeric(lme4::VarCorr(model)) / Pi^2 + 1)) / (1 + exp(pred1 / sqrt(3 * as.numeric(lme4::VarCorr(model)) / Pi^2 + 1))),
            eta0 = exp(pred0 / sqrt(3 * as.numeric(lme4::VarCorr(model)) / Pi^2 + 1)) / (1 + exp(pred0 / sqrt(3 * as.numeric(lme4::VarCorr(model)) / Pi^2 + 1)))
          ) %>%
          dplyr::group_by(cluster) %>%
          dplyr::summarise(eta1 = mean(eta1), eta0 = mean(eta0)) %>%
          as.data.frame()

      }else if(family$link=="log"){

        eta <- data1 %>%
          dplyr::mutate(
            eta1 = exp(pred1 + as.numeric(lme4::VarCorr(model)) / 2),
            eta0 = exp(pred0 + as.numeric(lme4::VarCorr(model)) / 2)
          ) %>%
          dplyr::group_by(cluster) %>%
          dplyr::summarise(eta1 = mean(eta1), eta0 = mean(eta0)) %>%
          as.data.frame()

      }

    }

  }



  }

  #####################Point estimates using our proposed methods###############
  mu_C1 <- data_clus$A / data_clus$prob * (data_clus$Y - eta$eta1) + eta$eta1
  mu_C0 <- (1-data_clus$A) / (1-data_clus$prob) * (data_clus$Y - eta$eta0) + eta$eta0
  cate <- switch(scale,
                 "RD" = mean(mu_C1) - mean(mu_C0),
                 "RR" = mean(mu_C1)/mean(mu_C0),
                 "OR" =  mean(mu_C1)/(1-mean(mu_C1))/mean(mu_C0)*(1-mean(mu_C0)),
                 stop("Invalid scales specified."))
  mu_I1 <- mean(data_clus$N * mu_C1)/mean(data_clus$N)
  mu_I0 <- mean(data_clus$N * mu_C0)/mean(data_clus$N)
  iate <- switch(scale,
                 "RD" = mean(mu_I1) - mean(mu_I0),
                 "RR" = mean(mu_I1)/mean(mu_I0),
                 "OR" =  mean(mu_I1)/(1-mean(mu_I1))/mean(mu_I0)*(1-mean(mu_I0)),
                 stop("Invalid scales specified."))

  if (check_log) {
    means <- rbind(cATE = c(treatment = mean(mu_C1), control = mean(mu_C0)),
                   iATE = c(treatment = mu_I1, control = mu_I0))
    if (is.null(binary_outcome)) binary_outcome <- all(data1$Y %in% c(0, 1))
    validate_mrs_log_means(means[estimands, , drop = FALSE], scale,
                           binary_outcome)
    selected <- c(cATE = cate, iATE = iate)[estimands]
    if (any(!is.finite(selected)) || any(selected <= 0)) {
      stop("Log inference requires finite, strictly positive MRS ratios.",
           call. = FALSE)
    }
  }

  contrasts <- if (identical(estimands, c("cATE", "iATE"))) {
    c(cate, iate, cate - iate)
  } else {
    c(cATE = cate, iATE = iate)[estimands]
  }
  if (weighted_model && any(!is.finite(contrasts))) {
    stop("The weighted-model MRS contrast is not finite on the requested scale.",
         call. = FALSE)
  }

  test_NICS <-  cate - iate
  return(list(data1,
              data_clus,
              c(cate,iate,test_NICS)))
}
