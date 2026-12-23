# ==============================================================================
# Max-linear baselines for the revision experiments.
#
#   gkl(X)      Gissibl, Kluppelberg & Lauritzen (2021, SJS), Algorithm 5.1:
#               j in an(i) iff the minimal ratio X_i / X_j is attained at least twice;
#               b_ji = that minimum; minimal DAG: j -> i iff b_ji > max_k b_jk b_ki.
#               Designed for the exact (noise-free) recursive max-linear model.
#   qtree(X)    Tran, Buck & Kluppelberg (2024, JRSSB), Algorithm 1 (fixed parameters):
#               on log data, for each edge j -> i the quantile-to-mean gap
#               w_ij = (mean(D) - Q_D(r))^2 / n_ij, D = {x_i - x_j : x_j > Q_xj(alpha)};
#               output the minimum root-directed spanning tree (Chu-Liu/Edmonds over
#               all roots, via networkx). Defaults r = 0.05 and alpha = 0.9, the values the
#               authors use for their data applications. Designed for root-directed trees.
# Both return A with A[j, i] = 1 for an edge j -> i.
# ==============================================================================

gkl <- function(X, tol = 1e-10, tol2 = 1e-9) {
  p <- ncol(X); B <- diag(p)
  for (j in 1:p) for (i in 1:p) if (i != j) {
    y <- X[, i] / X[, j]; m <- min(y)
    if (sum(y <= m * (1 + tol)) >= 2) B[j, i] <- m
  }
  A <- matrix(0, p, p)
  for (j in 1:p) for (i in 1:p) if (i != j && B[j, i] > 0) {
    ks <- setdiff(which(B[j, ] > 0 & B[, i] > 0), c(i, j))
    best <- if (length(ks)) max(B[j, ks] * B[ks, i]) else 0
    if (B[j, i] > best * (1 + tol2)) A[j, i] <- 1
  }
  A
}

.qtree_py <- '
import sys, numpy as np, networkx as nx
from networkx.algorithms.tree.branchings import minimum_spanning_arborescence
W = np.loadtxt(sys.argv[1], delimiter=",")
p = W.shape[0]; G = nx.DiGraph()
# root-directed tree: every non-root node has one outgoing edge j -> i.
# Reverse to i -> j and take a minimum spanning arborescence (one incoming edge per node, any root).
for j in range(p):
    for i in range(p):
        if i != j: G.add_edge(i, j, weight=W[j, i])
T = minimum_spanning_arborescence(G, attr="weight")
A = np.zeros((p, p), dtype=int)
for (i, j) in T.edges(): A[j, i] = 1
np.savetxt(sys.argv[2], A, fmt="%d", delimiter=",")
'

qtree <- function(X, r = 0.05, alpha = 0.9) {
  x <- log(as.matrix(X)); p <- ncol(x)
  W <- matrix(0, p, p)
  for (j in 1:p) {
    keep <- x[, j] > quantile(x[, j], alpha)
    if (alpha == 0) keep[] <- TRUE
    for (i in 1:p) if (i != j) {
      D <- x[keep, i] - x[keep, j]
      W[j, i] <- (mean(D) - unname(quantile(D, r)))^2 / length(D)
    }
  }
  f_w <- tempfile(fileext = ".csv"); f_a <- tempfile(fileext = ".csv"); f_py <- tempfile(fileext = ".py")
  on.exit(unlink(c(f_w, f_a, f_py)))
  writeLines(.qtree_py, f_py)
  write.table(W, f_w, sep = ",", row.names = FALSE, col.names = FALSE)
  status <- system2("python3", c(f_py, f_w, f_a), stdout = FALSE, stderr = FALSE)
  if (status != 0) stop("qtree: arborescence step failed")
  as.matrix(read.table(f_a, sep = ","))
}
