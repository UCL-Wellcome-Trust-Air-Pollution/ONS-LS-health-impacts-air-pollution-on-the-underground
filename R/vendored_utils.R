# Vendored from lmtp (Williams & Diaz), R/utils.R, R/make_folds.R, R/recombine.R,
# commit f04a2b47f46debc515ce4ae778e05ebfde922c44. Verbatim logic (renamed wlt_ prefix).
# NOTE: unlike stock lmtp, cross-fitting here is done with a plain for-loop over folds
# (estimator.R) rather than `future::future()` -- no parallel-backend dependency for this
# first pass. get_folded_data()/make_folds()/recombine() themselves are unchanged.

wlt_get_folded_data <- function(data, folds, index) {
  list(
    train = data[folds[[index]]$training_set, , drop = FALSE],
    valid = data[folds[[index]]$validation_set, , drop = FALSE]
  )
}

wlt_fix_censoring_ind <- function(data, cens) {
  if (is.null(cens)) {
    return(data)
  }
  for (ce in cens) {
    data[[ce]] <- ifelse(is.na(data[[ce]]), 0, data[[ce]])
  }
  data
}

wlt_bound <- function(x, p = 1e-05) {
  pmax(pmin(x, 1 - p), p)
}

wlt_trim <- function(x, trim) {
  pmin(x, quantile(x, trim, na.rm = TRUE))
}

`%and%` <- function(o, r) {
  i <- vector("logical", length(o))
  for (j in seq_along(o)) {
    if (is.na(r[j]) & !is.na(o[j])) {
      i[j] <- o[j]
    } else if (!is.na(r[j]) & is.na(o[j])) {
      i[j] <- r[j]
    } else {
      i[j] <- o[j] & r[j]
    }
  }
  i
}

wlt_make_folds <- function(data, V = 10, strata_ids = NULL, cluster_ids = NULL) {
  n <- nrow(data)
  folds <- vector("list", V)

  if (V == 1) {
    folds[[1]] <- list(training_set = seq_len(n), validation_set = seq_len(n))
    return(folds)
  }

  if (is.null(cluster_ids)) {
    unit_to_rows <- as.list(seq_len(n))
    unit_strata <- if (is.null(strata_ids)) rep("1", n) else as.character(strata_ids)
  } else {
    cluster_chr <- as.character(cluster_ids)
    unique_clusters <- unique(cluster_chr)
    unit_to_rows <- lapply(unique_clusters, function(cl) which(cluster_chr == cl))

    if (is.null(strata_ids)) {
      unit_strata <- rep("1", length(unique_clusters))
    } else {
      strata_chr <- as.character(strata_ids)
      unit_strata <- vapply(unique_clusters, function(cl) {
        s <- strata_chr[cluster_chr == cl]
        tab <- table(s)
        names(tab)[which.max(tab)]
      }, character(1))
    }
  }

  n_units <- length(unit_to_rows)
  if (V > n_units) {
    warning(sprintf("`folds` (%d) exceeds the number of units (%d); defaulting to leave-one-out cross-validation", V, n_units))
    V <- n_units
    folds <- vector("list", V)
  }

  fold_of_unit <- integer(n_units)
  for (s in unique(unit_strata)) {
    idx <- which(unit_strata == s)
    shuffled <- sample(idx)
    fold_of_unit[shuffled] <- rep(seq_len(V), length.out = length(shuffled))
  }

  for (j in seq_len(V)) {
    val_units <- which(fold_of_unit == j)
    train_units <- which(fold_of_unit != j)
    folds[[j]] <- list(
      training_set = sort(unlist(unit_to_rows[train_units], use.names = FALSE)),
      validation_set = sort(unlist(unit_to_rows[val_units], use.names = FALSE))
    )
  }

  folds
}

wlt_recombine <- function(x, folds) {
  i <- Reduce(c, lapply(folds, function(f) f[["validation_set"]]))
  x[order(i), , drop = FALSE]
}

wlt_rbind_depth <- function(x, n) {
  Reduce(rbind, lapply(x, function(x) x[[n]]))
}
