library(MRStdCRT)
source(file.path("helpers", "weighted-reference.R"))

# Encodings and user column labels must not change the statistical analysis.
# In particular, passing character IDs directly to geeglm can silently coerce
# them to NA; comparison of both point estimates and paired inference catches
# that problem rather than merely checking whether the call succeeds.
encoding_no_warning <- function(expr) {
  withCallingHandlers(force(expr), warning = function(w) {
    stop("Unexpected input-encoding warning: ", conditionMessage(w),
         call. = FALSE)
  })
}

encoding_point <- function(data, weights, method = "GEE", family = gaussian(),
                            formula = outcome ~ intervention * x + H,
                            cluster = "cluster") {
  point <- getFromNamespace(if (weights == "estimand_specific")
    "mrs_estimand_specific_point" else "MRStdCRT_point", "MRStdCRT")
  args <- list(formula = formula, data = data, cluster = cluster,
               trt = "intervention", trtprob = rep(.5, nrow(data)),
               family = family, corstr = "exchangeable", method = method,
               scale = "RD")
  if (weights != "estimand_specific") args$model_weights <- weights
  encoding_no_warning(do.call(point, args))[[3L]]
}

encoding_weights <- c("none", "inverse_cluster_size", "estimand_specific")
encoding_data <- weighted_fixture()
encoding_configs <- list(
  list(method = "GEE", family = gaussian(), outcome = "continuous"),
  list(method = "GEE", family = binomial(), outcome = "binary"),
  list(method = "LMM", family = gaussian(), outcome = "continuous"),
  list(method = "GLMM", family = gaussian(), outcome = "continuous"),
  list(method = "GLMM", family = binomial(), outcome = "binary"))

# TRUE/FALSE is an explicitly supported representation of the 0/1 assignment.
# Exercise prediction as well as fitting, including treatment interactions.
for (config in encoding_configs) {
  numeric_data <- encoding_data
  numeric_data$outcome <- numeric_data[[config$outcome]]
  logical_data <- numeric_data
  logical_data$intervention <- as.logical(logical_data$intervention)
  for (weights in encoding_weights) {
    expected <- encoding_point(numeric_data, weights, config$method,
                                config$family)
    actual <- encoding_point(logical_data, weights, config$method,
                              config$family)
    assert_close(actual, expected, label = paste(config$method, weights,
                                                "logical treatment"))
  }
}

numeric_data <- encoding_data
numeric_data$outcome <- numeric_data$continuous
set.seed(8129)
numeric_data <- numeric_data[sample(nrow(numeric_data)), ]
id_encodings <- list(
  character = paste0("site-", numeric_data$cluster),
  factor = factor(paste0("site-", numeric_data$cluster),
                  levels = paste0("site-", 12:1)),
  factor_unused = factor(paste0("site-", numeric_data$cluster),
                         levels = c(paste0("site-", 12:1), "unused_site")),
  nonconsecutive = 17 * numeric_data$cluster + 0.25)
for (weights in encoding_weights) {
  expected <- encoding_point(numeric_data, weights)
  for (ids in id_encodings) {
    encoded_data <- numeric_data
    encoded_data$cluster <- ids
    assert_close(encoding_point(encoded_data, weights), expected,
                 label = paste(weights, "cluster ID representation"))
  }
}

# Named cluster probabilities must continue to follow IDs through sorted model
# frames and the shared deletion loop. These deliberately vary by cluster.
encoding_full <- function(data, probability) encoding_no_warning(MRStdCRT_fit(
  outcome ~ intervention * x + H, data, "cluster", "intervention", probability,
  method = "GEE", family = gaussian(), corstr = "exchangeable", scale = "RD",
  model_weights = "estimand_specific"))
row_probability <- .35 + .02 * numeric_data$cluster
expected_full <- encoding_full(numeric_data, row_probability)
for (ids in id_encodings) {
  encoded_data <- numeric_data
  encoded_data$cluster <- ids
  first <- !duplicated(ids)
  probability <- setNames(row_probability[first], as.character(ids[first]))
  probability <- rev(probability)
  actual <- encoding_full(encoded_data, probability)
  assert_close(actual$estimate, expected_full$estimate,
                 label = "Encoded cluster full jackknife estimates")
  assert_close(actual$ics, expected_full$ics,
                 label = "Encoded cluster paired jackknife ICS")
}
logical_data <- numeric_data
logical_data$intervention <- as.logical(logical_data$intervention)
actual <- encoding_full(logical_data, row_probability)
assert_close(actual$estimate, expected_full$estimate)
assert_close(actual$ics, expected_full$ics)

# These are ordinary user covariate names. Rename the ID first so "cluster"
# can itself be tested as a covariate, and retain its treatment interaction.
reserved_data <- numeric_data
names(reserved_data)[names(reserved_data) == "cluster"] <- "site_id"
for (weights in encoding_weights) {
  expected <- encoding_point(reserved_data, weights, cluster = "site_id")
  for (covariate_name in c("prob", "A", "Y", "cluster", "N")) {
    renamed <- reserved_data
    names(renamed)[names(renamed) == "x"] <- covariate_name
    model_formula <- as.formula(paste("outcome ~ intervention *",
                                     covariate_name, "+ H"))
    actual <- encoding_point(renamed, weights, formula = model_formula,
                               cluster = "site_id")
    assert_close(actual, expected,
                 label = paste(weights, "covariate named", covariate_name))
  }
}

cat("Input encoding and reserved-column regression checks passed.\n")
