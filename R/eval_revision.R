# ==============================================================================
# Evaluation helpers for the revision experiments.
#   metrics(Tg, A, U, conf_adj): directed and skeleton metrics against target Tg
#   orient_by_order(cand, ord):  orient a candidate set by a causal order
# ==============================================================================

# A: directed estimate (A[i, j] = 1 for i -> j); U: undirected estimate (symmetric).
metrics <- function(Tg, A, U = 0 * A, conf_adj = NULL) {
  Tg <- Tg > 0; A <- A > 0; U <- U > 0
  sk_T <- Tg | t(Tg); sk_E <- A | t(A) | U; ut <- upper.tri(Tg)
  tp <- sum(A & Tg); ne <- sum(A); nt <- sum(Tg)
  prec <- if (ne) tp / ne else NA; rec <- tp / nt
  stp <- sum(sk_T & sk_E & ut); sne <- sum(sk_E & ut); snt <- sum(sk_T & ut)
  # non-transitive true edges (always in the core): i -> j with i not an ancestor of another parent of j
  Rc <- (function(G) { R <- G; repeat { R2 <- R | ((R %*% R) > 0); if (all(R2 == R)) return(R2); R <- R2 } })(Tg)
  ntr <- Tg
  for (j in which(colSums(Tg) > 1)) for (i in which(Tg[, j])) if (any(Rc[i, setdiff(which(Tg[, j]), i)])) ntr[i, j] <- FALSE
  shd <- sum(xor(sk_T, sk_E) & ut) + sum(A & t(Tg)) + sum(U & sk_T & ut)
  c(prec = prec, rec = rec, F1 = if (is.na(prec) || prec + rec == 0) 0 else 2 * prec * rec / (prec + rec),
    rev = sum(A & t(Tg)), skel_F1 = 2 * stp / (sne + snt), shd = shd,
    rec_core = sum(A & ntr) / max(1, sum(ntr)), n_est = ne, n_true = nt,
    conf_FP = if (is.null(conf_adj)) NA else {               # false skeleton edges between co-confounded nodes
      CC <- (t(conf_adj) %*% conf_adj) > 0; sum(sk_E & !sk_T & CC & ut) })
}

orient_by_order <- function(cand, ord) {
  pos <- match(seq_len(ncol(cand)), ord); A <- cand * 0
  A[cand & outer(pos, pos, "<")] <- 1; A
}

