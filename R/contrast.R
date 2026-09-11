# Pointwise contrasts between two fits computed on the SAME data -- mirrors lmtp's
# lmtp_contrast() (lmtp/R/contrasts.R), implemented via the difference-of-influence-functions
# approach directly, rather than depending on the (GitHub-only, not inspectable from this
# environment) `ife` package's arithmetic-operator overloading that lmtp_contrast() relies on.
#
# WHY NOT Var(psi1) + Var(psi2): the two fits share the same n subjects -- for
# wave_lmtp_survival() specifically, every truncated horizon re-estimates from the same
# underlying data -- so the point estimates are correlated, typically positively (shared
# nuisance estimation, shared sampling variability). The correct variance for a difference of
# two EIF-based estimators computed on the SAME sample is the variance of the PAIRED difference
# phi_1i - phi_2i, not the naive sum of each estimator's own variance. This is standard
# semiparametric efficiency theory: the influence function of a linear (or, via the delta
# method, smooth nonlinear) combination of parameters is the same combination of the individual
# influence functions. Summing the two variances independently ignores the covariance and is
# anti-conservative when the correlation is negative, needlessly conservative when positive --
# either way, wrong.
#
# ALIGNMENT REQUIREMENT: this only works if fit1$eif and fit2$eif are aligned by subject/row,
# which holds whenever both fits were built from the same `data` argument -- wlt_recombine()
# (vendored_utils.R) always restores the *original* input row order regardless of how
# cross-fitting folds were internally shuffled, so this alignment is automatic, not something
# you need to arrange yourself.

# Single-horizon pairwise contrast (two "wlt_tmle" fit objects). type = "rr"/"or" propagate the
# EIF through the delta method (g'(psi) * phi_i), matching how a smooth transform of an
# EIF-based estimator is handled generally -- log(psi) has derivative 1/psi, logit(psi) has
# derivative 1/(psi*(1-psi)).
wlt_contrast_single <- function(fit1, fit2, type = c("additive", "rr", "or")) {
  type <- match.arg(type)

  if (length(fit1$eif) != length(fit2$eif)) {
    stop("fit1 and fit2 have different numbers of observations -- are they fit on the same data?")
  }

  id <- fit1$task$id
  weights <- fit1$task$weights
  if (!isTRUE(all.equal(id, fit2$task$id))) {
    warning("fit1 and fit2 have different `id` values -- check they were fit on the same data (same row order), otherwise this contrast is not valid.")
  }

  psi1 <- fit1$estimate; psi2 <- fit2$estimate
  phi1 <- fit1$eif; phi2 <- fit2$eif

  if (type == "additive") {
    estimate <- psi1 - psi2
    phi_delta <- phi1 - phi2
  } else if (type == "rr") {
    estimate <- log(psi1 / psi2)
    phi_delta <- phi1 / psi1 - phi2 / psi2
  } else {
    estimate <- log(psi1 / (1 - psi1)) - log(psi2 / (1 - psi2))
    phi_delta <- phi1 / (psi1 * (1 - psi1)) - phi2 / (psi2 * (1 - psi2))
  }

  se <- wlt_influence_se(phi_delta, estimate, weights, id)

  out <- data.frame(
    estimate = estimate,
    std.error = se,
    conf.low = estimate - qnorm(0.975) * se,
    conf.high = estimate + qnorm(0.975) * se
  )
  out$p.value <- pnorm(abs(out$estimate) / out$std.error, lower.tail = FALSE) * 2

  if (type %in% c("rr", "or")) {
    out$estimate <- exp(out$estimate)
    out$conf.low <- exp(out$conf.low)
    out$conf.high <- exp(out$conf.high)
  }

  out
}

#' Contrast two wave_lmtp_tmle() fits, or two wave_lmtp_survival() curves pointwise
#'
#' @param fit1,fit2 either two "wlt_tmle" fits (from wave_lmtp_tmle()), or two "wlt_survival"
#'   curves (from wave_lmtp_survival()) of the same length -- must be built from the same data.
#' @param type "additive" (psi1 - psi2, the default), "rr" (risk ratio, exp of the delta-method
#'   contrast on the log scale), or "or" (odds ratio, same on the logit scale).
#' @return data.frame with one row (single-fit contrast) or one row per period (curve contrast):
#'   estimate, std.error, conf.low, conf.high, p.value (and a leading `time` column for curves).
wave_lmtp_contrast <- function(fit1, fit2, type = c("additive", "rr", "or")) {
  type <- match.arg(type)

  is_curve1 <- inherits(fit1, "wlt_survival")
  is_curve2 <- inherits(fit2, "wlt_survival")
  if (is_curve1 != is_curve2) {
    stop("fit1 and fit2 must both be wlt_survival curves, or both be single wlt_tmle fits -- not one of each.")
  }

  if (!is_curve1) {
    return(wlt_contrast_single(fit1, fit2, type = type))
  }

  if (length(fit1) != length(fit2)) {
    stop("fit1 and fit2 have different numbers of periods -- are they curves over the same time_horizon?")
  }

  rows <- lapply(seq_along(fit1), function(t) {
    cbind(time = t, wlt_contrast_single(fit1[[t]], fit2[[t]], type = type))
  })
  do.call(rbind, rows)
}
