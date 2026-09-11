# Vendored from lmtp (Williams & Diaz), R/sl.R, commit f04a2b47f46debc515ce4ae778e05ebfde922c44.
# Same logic, with: (1) function/class names prefixed `wlt_`/`wlt_ensemble` to avoid colliding
# with anything on the search path when these scripts are source()'d directly into an
# environment (the original lives inside lmtp's package namespace, so it never collides there);
# (2) `cli::cli_abort` replaced with base `stop()` to avoid an extra dependency;
# (3) the `ifelse(...)[[1]]` family-selection idiom replaced with a plain `if/else` (equivalent,
#     clearer under R CMD check-style linting).

wlt_run_ensemble <- function(data, y, learners, outcome_type, id, folds) {
  n_ids <- length(unique(data[[id]]))
  if (folds > n_ids) {
    stop(sprintf(
      "The number of Super Learner folds (%d) exceeds the number of unique IDs (%d) in the training data.",
      folds, n_ids
    ))
  }
  family <- if (outcome_type == "binomial") binomial() else gaussian()
  cv_control <- SuperLearner::SuperLearner.CV.control(V = folds)
  features <- setdiff(names(data), c(id, y))
  X <- data[, features, drop = FALSE]
  Y <- data[[y]]
  fit <- SuperLearner::SuperLearner(
    Y, X, family = family, SL.library = learners,
    id = data[[id]], method = "method.NNLS",
    env = environment(SuperLearner::SuperLearner),
    cvControl = cv_control
  )

  class(fit) <- append("wlt_ensemble", class(fit))
  fit
}

#' @export
predict.wlt_ensemble <- function(object, newdata, tol = .Machine$double.eps, ...) {
  pred <- NextMethod("predict", newdata = newdata[, object$varNames], onlySL = TRUE)
  pred <- pred$pred[, 1]
  if (is.null(tol)) {
    return(pred)
  }
  wlt_bound(pred, tol)
}
