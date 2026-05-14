# ==============================================================================
# Skeleton Estimation via Nodewise Tail LASSO
#
# Functions (low-level):
#   preprocess_tail(X, k_pot, q_conf)          — tail preprocessing
#   estimate_skeleton_scores(Z, S, lambda)      — nodewise LASSO scores
#   binarise_skeleton(score_mat, deg_cap)       — degree-capped binarisation
#
# Functions (high-level):
#   run_skeleton(Z, S, deg_cap, lambda)         — for simulation (Z already computed)
#   estimate_skeleton(X, k_pot, q_conf, ...)    — for real data (raw X as input)
# ==============================================================================

suppressPackageStartupMessages({
  library(glmnet)
  library(igraph)
})

# ------------------------------------------------------------------------------
# 1. Tail Preprocessing
# ------------------------------------------------------------------------------

.pareto_col <- function(x) {
  n <- length(x)
  n / (n + 1 - rank(x))
}

.uniform_col <- function(x) {
  n <- length(x)
  rank(x) / (n + 1)
}

#' Preprocess raw data into tail quantities
#'
#' @param X      n x p raw data matrix
#' @param k_pot  number of tail rows to retain
#' @param q_conf quantile threshold for common factor S_t
#'
#' @return list(Z, S, idx_exc, k_exc)
preprocess_tail <- function(X, q_conf = 0.90, P = NULL) {
  n <- nrow(X)
  
  X_pareto <- apply(X, 2, .pareto_col)
  col_thresh <- apply(X_pareto, 2, quantile, probs = q_conf)
  exceed_mat <- sweep(X_pareto, 2, col_thresh, ">")
  idx_exc    <- which(rowSums(exceed_mat) > 0)
  Z <- log(X_pareto[idx_exc, , drop = FALSE])

  if (!is.null(P)) {
    S <- scale(as.matrix(P)[idx_exc, , drop = FALSE])  # keep as matrix
  } else {
    pareto_thresh <- 1 / (1 - q_conf)
    S <- as.numeric(scale(rowSums(X_pareto[idx_exc, , drop = FALSE] > pareto_thresh)))
  }
  list(Z = Z, S = S)
}

# ------------------------------------------------------------------------------
# 2. Nodewise Tail LASSO
# ------------------------------------------------------------------------------

.lasso_node <- function(Z, S, j, lambda, s_penalty = 0) {
  X_pred <- Z[, -j, drop = FALSE]
  
  if (!is.null(S)) {
    S     <- as.matrix(S)
    n_s   <- ncol(S)
    pen   <- c(rep(1, ncol(X_pred)), rep(s_penalty, n_s))
    X_fit <- cbind(X_pred, S)
  } else {
    pen   <- rep(1, ncol(X_pred))
    X_fit <- X_pred
  }
  
  fit <- glmnet(X_fit, Z[, j],
                family = "gaussian",
                alpha = 1, lambda = lambda,
                intercept = TRUE, standardize = FALSE,
                penalty.factor = pen)
  
  coefs <- as.vector(coef(fit))[-1]
  abs(coefs[seq_len(ncol(X_pred))])
}

#' Nodewise tail LASSO scores
#'
#' @param Z      k x p log-Pareto tail matrix
#' @param S      length-k scaled common factor
#' @param lambda LASSO penalty (default: sqrt(log(p+1)/k))
#'
#' @return p x p symmetrised score matrix
estimate_skeleton_scores <- function(Z, S, lambda = NULL, s_penalty = 0) {
  k <- nrow(Z); p <- ncol(Z)
  if (is.null(lambda)) lambda <- sqrt(log(p + 1) / k)
  
  score <- matrix(0, p, p)
  for (j in seq_len(p)) {
    node_scores                <- .lasso_node(Z, S, j, lambda, s_penalty)
    score[j, setdiff(1:p, j)] <- node_scores
  }
  
  sym <- pmax(score, t(score))
  diag(sym) <- 0
  sym
}

# ------------------------------------------------------------------------------
# 3. Binarise with Degree Cap
# ------------------------------------------------------------------------------

#' Degree-capped binarisation of score matrix
#'
#' @param score_mat p x p symmetric score matrix
#' @param deg_cap   max neighbours per node
#'
#' @return p x p symmetric binary adjacency matrix
binarise_skeleton <- function(score_mat, deg_cap, rule = c("OR", "AND")) {
  rule <- match.arg(rule)
  p   <- nrow(score_mat)
  bin <- matrix(0L, p, p, dimnames = dimnames(score_mat))
  
  for (j in seq_len(p)) {
    s   <- replace(score_mat[j, ], j, 0)
    nbr <- order(s, decreasing = TRUE)[seq_len(deg_cap)]
    nbr <- nbr[s[nbr] > 0]
    if (length(nbr)) bin[j, nbr] <- 1L
  }
  
  out <- if (rule == "OR") {
    (pmax(bin, t(bin)) > 0L) * 1L
  } else {
    (pmin(bin, t(bin)) > 0L) * 1L
  }
  diag(out) <- 0L
  out
}

# ------------------------------------------------------------------------------
# 4. High-level interfaces
# ------------------------------------------------------------------------------

#' Skeleton estimation from pre-computed tail data (for simulation)
#'
#' @param Z       k x p log-Pareto tail matrix
#' @param S       length-k proxy vector
#' @param deg_cap max degree per node (default: 10)
#' @param lambda  LASSO penalty (default: auto)
#'
#' @return list(skel_bin, skel_score)
run_skeleton <- function(Z, S, deg_cap = 10, lambda = NULL, s_penalty = 0, rule = "OR") {
  score    <- estimate_skeleton_scores(Z, S, lambda, s_penalty)
  skel_bin <- binarise_skeleton(score, deg_cap, rule)
  list(skel_bin = skel_bin, skel_score = score)
}
