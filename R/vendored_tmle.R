# Vendored from lmtp (Williams & Diaz), R/tmle.R:104-110, commit f04a2b47f46debc515ce4ae778e05ebfde922c44.
# Verbatim logic. `update()` is renamed `wlt_update()`: the original name shadows base::update()
# when sourced into a global/attached environment (it doesn't collide inside lmtp's package
# namespace, where it's never exported) -- silently masking stats::update() for the rest of an
# interactive session is exactly the kind of footgun we don't want in a sourced-script workflow.

wlt_fluc <- function(y, offset, weights) {
  suppressWarnings(glm(y ~ offset(qlogis(offset)), weights = weights, family = "binomial"))
}

wlt_update <- function(fluc, pred) {
  wlt_bound(plogis(qlogis(pred) + coef(fluc)))
}
