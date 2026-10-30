library(MRStdCRT)
source(file.path("helpers", "weighted-reference.R"))

d <- weighted_fixture()
configurations <- list(
  list(method = "GEE", family = gaussian(), outcome = "continuous"),
  list(method = "GEE", family = binomial(), outcome = "binary"),
  list(method = "GEE", family = poisson(), outcome = "count"),
  list(method = "LMM", family = gaussian(), outcome = "continuous"),
  list(method = "GLMM", family = gaussian(), outcome = "continuous"),
  list(method = "GLMM", family = binomial(), outcome = "binary"),
  list(method = "GLMM", family = poisson(), outcome = "count"))
for (config in configurations) {
  d$outcome <- d[[config$outcome]]
  correlations <- if (config$method == "GEE")
    c("independence", "exchangeable") else "exchangeable"
  for (correlation in correlations) {
    ref <- reference_fitting(d, config$method, config$family, correlation)
    compare_internal_predictions(ref, config$method, config$family, correlation)
    aggregation <- reference_aggregate(ref)
    actual <- package_point(d, config$method, config$family, correlation)
    assert_close(actual, reference_effect(aggregation$means), 1e-7, 1e-7)
    stopifnot(max(abs(aggregation$correction)) > 1e-6)
  }
}

# The same fitted predictions determine both target-specific MRS means.
d$outcome <- d$binary
ref <- reference_aggregate(reference_fitting(d, "GLMM", binomial()))
rd <- package_point(d, "GLMM", binomial(), scale = "RD")
rr <- package_point(d, "GLMM", binomial(), scale = "RR")
or <- package_point(d, "GLMM", binomial(), scale = "OR")
assert_close(recover_means(rd, rr), ref$means, 1e-7, 1e-7)
assert_close(rr, reference_effect(ref$means, "RR"), 1e-7, 1e-7)
assert_close(or, reference_effect(ref$means, "OR"), 1e-7, 1e-7)

d$outcome <- d$continuous
ref <- reference_fitting(d, interactions = TRUE)
compare_internal_predictions(ref, "GEE", gaussian(), "exchangeable", TRUE)
assert_close(package_point(d, formula = outcome ~ intervention * x + H),
             reference_effect(reference_aggregate(ref)$means))

shuffled <- d[sample(nrow(d)), ]
shuffled$cluster <- paste0("site-", shuffled$cluster * 7 + 4)
prob <- setNames(seq(0.35, 0.65, length.out = 12), sort(unique(shuffled$cluster)))
prob_row <- unname(prob[shuffled$cluster])
ref <- reference_fitting(shuffled, probability = prob_row)
assert_close(package_point(shuffled, probability = prob_row),
             reference_effect(reference_aggregate(ref)$means))

# Reserved-looking user covariates retain their values during preprocessing.
renamed <- d
names(renamed)[names(renamed) == "x"] <- "prob"
names(renamed)[names(renamed) == "H"] <- "N"
assert_close(package_point(renamed, formula = outcome ~ intervention + prob + N),
             package_point(d))

expect_weighted_error(MRStdCRT_fit(outcome ~ x, d, "cluster", "intervention",
  method = "GEE", corstr = "independence", scale = "RD", model_weights = "bad"),
  "arg.*should be one of")
expect_weighted_error(package_point(d, method = "GLM"), "GEE.*LMM.*GLMM")
expect_weighted_error(package_point(d, corstr = "ar1"), "independence.*exchangeable")
expect_weighted_error(package_point(d, method = "LMM", family = binomial()),
                      "Weighted LMM")
bad <- d
bad$x[1] <- NA_real_
expect_weighted_error(package_point(bad), "complete.*finite")
bad <- d
bad$outcome <- bad$binary + 1
expect_weighted_error(package_point(bad, "GLMM", binomial()), "0 or 1")
bad$outcome <- bad$count + 0.5
expect_weighted_error(package_point(bad, "GLMM", poisson()), "non-negative integer")
singular <- d
singular$duplicate <- singular$x
expect_weighted_error(package_point(singular,
  formula = outcome ~ intervention + x + duplicate + H),
  "rank|singular|finite|converge")

failed_replicate <- d
failed_replicate$H <- as.numeric(failed_replicate$cluster == 1)
expect_weighted_error(package_fit(failed_replicate, corstr = "independence"),
                      "deleting cluster.*1")
check_likelihood <- getFromNamespace("mrs_check_mixed_likelihood", "MRStdCRT")
expect_weighted_error(check_likelihood(function(x) -(x - 2)^2, 0, -4),
                      "stationarity")
check_likelihood(function(x) -x^2, 0, 0)

# CS-g equality is an additional cATE check in these cluster-predictor models.
for (outcome in c("continuous", "binary")) {
  d$outcome <- d[[outcome]]
  d$Freq <- ave(rep(1, nrow(d)), d$cluster, FUN = sum)
  family <- if (outcome == "continuous") gaussian() else binomial()
  for (correlation in c("independence", "exchangeable")) {
    ref <- reference_cs_gee(d, family, correlation)
    assert_close(ref$correction["cATE", ], c(0, 0), 2e-6, 0)
    actual <- package_point(d, family = family, corstr = correlation,
                            formula = outcome ~ intervention * Freq)
    assert_close(actual[1], diff(rev(ref$gcomp["cATE", ])), 2e-6, 2e-6)
  }
}

cat("Weighted-model regression tests passed.\n")
