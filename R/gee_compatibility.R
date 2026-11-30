mrs_with_gee_compatibility <- function(expr) {
  withCallingHandlers(expr, deprecatedWarning = function(w) {
    call <- conditionCall(w)
    # geepack 1.3.13 uses the bare-component interface deprecated in R 4.7.
    if (identical(w$old,
                  "passing a bare name as 'component' to model.extract()") &&
        is.call(call) && length(call) == 3L &&
        identical(call[[1L]], quote(model.extract)) &&
        is.symbol(call[[3L]]) &&
        as.character(call[[3L]]) %in% c("id", "waves")) {
      invokeRestart("muffleWarning")
    }
  })
}
