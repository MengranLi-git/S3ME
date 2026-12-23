# ==============================================================================
# Scalings with thresholding (Kluppelberg and Krali 2021; Kluppelberg and Krali 2026, arXiv 2504.00523),
# implemented from the description in Sections 4-7 of the 2026 paper (no public code available).
#   1. Margins -> Frechet(2) by the empirical integral transform, eq. (29).
#   2. Squared scalings of max-projections from the empirical angular measure of the sub-vector involved,
#      Euclidean norm, k largest radii, factor |I|/k, eqs. (28) and (30).
#   3. Algorithm 1 (causal order in generations) with a = 1.3, eps = 0.1.
#   4. Algorithm 2 (squared coefficient matrix from scalings), entries between nodes of the same
#      generation set to zero, negative values clipped, rows standardised.
#   5. Hard thresholding of the estimated coefficient matrix to the minimum max-linear DAG with delta.
# Convention: adjacency A[j, i] = 1 means edge j -> i (as elsewhere in this codebase).
# ==============================================================================

.frechet2 <- function(X) {
  n <- nrow(X)
  apply(X, 2, function(x) (-log(rank(x, ties.method = "average") / (n + 1)))^(-1/2))
}

# squared scaling of f(omega) = (max over the "max" components, weighted)^2 for a sub-vector:
# R2 = squared norm of the sub-vector (vector over observations), Mx = the max-projection value
# (vector), m = number of components of the sub-vector
.sc2 <- function(R2, Mx, m, k) {
  top <- order(R2, decreasing = TRUE)[seq_len(k)]
  m / k * sum(Mx[top]^2 / R2[top])
}

# Algorithm 1: returns generation index (1 = sources) for every node
.kk_order <- function(X2, k, a = 1.3, eps = 0.1) {
  d <- ncol(X2); Xs <- X2^2
  gen <- rep(NA_integer_, d); O <- integer(0); step <- 0
  while (length(O) < d) {
    step <- step + 1
    Oc <- setdiff(seq_len(d), O)
    if (length(Oc) == 1) { gen[Oc] <- step; break }
    SO <- if (length(O)) rowSums(Xs[, O, drop = FALSE]) else 0
    MO <- if (length(O)) apply(X2[, O, drop = FALSE], 1, max) else 0
    mO <- length(O)
    # sigma^2_{M_{j,O}} for every j in Oc
    sjO <- vapply(Oc, function(j) .sc2(Xs[, j] + SO, pmax(X2[, j], MO), mO + 1, k), 0)
    names(sjO) <- Oc
    Delta <- matrix(Inf, d, d)
    for (i in Oc) for (j in Oc) if (i != j) {
      R2 <- Xs[, i] + Xs[, j] + SO
      s_a <- .sc2(R2, pmax(X2[, i], a * X2[, j], a * MO), mO + 2, k)
      s_1 <- .sc2(R2, pmax(X2[, i], X2[, j], MO), mO + 2, k)
      Delta[i, j] <- s_a - s_1 - (a^2 - 1) * sjO[as.character(j)]
    }
    cm <- apply(Delta[Oc, Oc, drop = FALSE], 2, min)        # column minima over i in Oc
    delta <- cm - max(cm); epsO <- eps * abs(max(cm))
    sel <- Oc[abs(delta) <= epsO]
    if (!length(sel)) sel <- Oc[which.max(cm)]
    gen[sel] <- step; O <- c(O, sel)
  }
  gen
}

# Algorithm 2 on a well-ordered relabelling: position 1 = last generation, position d = sources.
.kk_A <- function(X2, gen, k) {
  d <- ncol(X2); Xs <- X2^2
  ordn <- order(-gen, seq_len(d))                         # descendants first, sources last
  Y <- X2[, ordn, drop = FALSE]; Ys <- Xs[, ordn, drop = FALSE]; g <- gen[ordn]
  # tail sums/maxima over positions j..d
  S <- matrix(0, nrow(Y), d + 1); Mx <- matrix(0, nrow(Y), d + 1)
  for (j in d:1) { S[, j] <- S[, j + 1] + Ys[, j]; Mx[, j] <- pmax(Mx[, j + 1], Y[, j]) }
  sM <- function(from) if (from > d) 0 else .sc2(S[, from], Mx[, from], d - from + 1, k)   # sigma^2_{M_{from..d}}
  sMi <- function(i, from) .sc2(Ys[, i] + S[, from], pmax(Y[, i], Mx[, from]), 1 + d - from + 1, k)  # M_{i, from..d}
  tail <- vapply(seq_len(d + 1), function(f) if (f > d) 0 else sM(f), 0)
  A2 <- matrix(0, d, d)
  for (i in seq_len(d)) {
    if (i == d) { A2[d, d] <- 1; break }
    A2[i, i] <- tail[i] - tail[i + 1]
    if (i <= d - 2) for (j in (i + 1):(d - 1)) A2[i, j] <- sMi(i, j + 1) - tail[j + 1] - sum(A2[i, i:(j - 1)])
    A2[i, d] <- 1 - sum(A2[i, i:(d - 1)])
  }
  A2[outer(g, g, "==") & !diag(d)] <- 0                   # no relations within a generation
  A2 <- pmax(A2, 0); A2[lower.tri(A2)] <- 0
  Ah <- sqrt(A2); rs <- sqrt(rowSums(Ah^2)); rs[rs == 0] <- 1; Ah <- Ah / rs
  Afull <- matrix(0, d, d); Afull[ordn, ordn] <- Ah       # back to original labels: Afull[i, j] = a_ij
  Afull
}

# hard thresholding to the minimum max-linear DAG: edge j -> i iff a_ij > max_k a_ik a_kj / a_kk + delta,
# k ranging over nodes strictly between j and i in the estimated order with positive a_ik and a_kj
.kk_threshold <- function(Ah, gen, delta) {
  d <- ncol(Ah); E <- matrix(0, d, d)
  for (i in seq_len(d)) for (j in seq_len(d)) {
    if (i == j || Ah[i, j] <= 0 || gen[j] >= gen[i]) next
    ks <- which(gen > gen[j] & gen < gen[i] & Ah[i, ] > 0 & Ah[, j] > 0)
    alt <- if (length(ks)) max(Ah[i, ks] * Ah[ks, j] / diag(Ah)[ks]) else 0
    if (Ah[i, j] > alt + delta) E[j, i] <- 1
  }
  E
}

scalings_threshold <- function(X, k = floor(nrow(X)^0.7), a = 1.3, eps = 0.1,
                               deltas = c(0, 0.025, 0.05, 0.1)) {
  t0 <- Sys.time()
  X2 <- .frechet2(X)
  gen <- .kk_order(X2, k, a, eps)
  Ah <- .kk_A(X2, gen, k)
  dags <- lapply(deltas, function(dl) .kk_threshold(Ah, gen, dl)); names(dags) <- paste0("delta", deltas)
  list(dags = dags, A = Ah, gen = gen, time = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}
