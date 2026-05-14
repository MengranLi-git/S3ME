# ==============================================================================
# Orientation Functions: Greedy Tail DAG Learning
#
# Functions:
#   make_tail_weights(Z, mode, k)         — build weight matrix W
#   fit_node_score(Z, j, parents, S, W)   — WLS BIC score for one node
#   has_path(adj, from, to)               — cycle check helper
#   would_create_cycle(adj, i, j)         — cycle check
#   greedy_tail_dag(Z, S, W, cand, ...)   — main greedy search
#
# Usage:
#   source("R/skeleton.R")
#   source("R/orientation.R")
#
#   W   <- make_tail_weights(Z, mode = "Zpos")
#   res <- greedy_tail_dag(Z, S = S, W = W, cand = skel_bin,
#                          score_type = "bic", indeg_cap = 4, verbose = FALSE)
#   A_hat <- res$adj * 1
# ==============================================================================

# ------------------------------------------------------------------------------
# Build tail weight matrix W (n x p)
# mode = "Zpos" : W[i,j] = 1 if Z[i,j] > 0
# mode = "topk" : W[i,j] = 1 for top-k rows of column j
# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# WLS BIC score for node j given parents
# Z      : k_exc x p log-Pareto tail data
# j      : node index
# parents: integer vector of parent indices
# S      : length k_exc proxy vector or NULL
# W      : k_exc x p weight matrix or NULL (uniform if NULL)
# ------------------------------------------------------------------------------
fit_node_score <- function(Z, j, parents = integer(0), S = NULL, W = NULL,
                           score_type = c("bic", "l0"), lambda = 0.0,
                           gamma = 1.0, eps = 1e-12, robust_q = 0.05) {
  
  score_type <- match.arg(score_type)
  k <- nrow(Z); p <- ncol(Z)
  y <- Z[, j]
  w <- if (is.null(W)) rep(1.0, k) else if (is.matrix(W)) W[, j] else W
  
  # 1. Baseline noise floor (max-linear intercept)
  c_int <- unname(quantile(y, probs = robust_q, na.rm = TRUE))
  coefs <- c(`(Intercept)` = c_int)
  
  # 2. Extract predictors (S and parents)
  X_list <- list()
  if (!is.null(S)) {
    S <- as.matrix(S)
    for (s in seq_len(ncol(S))) X_list[[paste0("S", s)]] <- S[, s]
  }
  if (length(parents) > 0) {
    for (i in parents) X_list[[paste0("V", i)]] <- Z[, i]
  }
  
  # 3. Max-plus algebra fit: compute envelope
  if (length(X_list) == 0) {
    y_hat <- rep(c_int, k)
  } else {
    X <- do.call(cbind, X_list)
    c_predictors <- numeric(ncol(X))
    names(c_predictors) <- colnames(X)
    
    # Estimate max-plus coefficients via strict asymmetric lower bound
    for (col in seq_len(ncol(X))) {
      c_predictors[col] <- unname(quantile(y - X[, col], probs = robust_q, na.rm = TRUE))
    }
    
    # Build max-linear fitted values: y_hat = max(c_int, max_k(X_k + c_k))
    fit_matrix <- sweep(X, 2, c_predictors, "+")
    # Row-wise max via pmax
    y_hat <- pmax(c_int, do.call(pmax, as.data.frame(fit_matrix)))
    coefs <- c(coefs, c_predictors)
  }
  
  # 4. Validity check
  ok <- is.finite(y) & is.finite(y_hat) & is.finite(w) & (w > 0)
  if (!any(ok)) {
    return(list(score = Inf, rss = Inf, sumw = 0, coef = rep(NA_real_, length(coefs))))
  }
  
  # 5. Compute L1 absolute error (aligned with extreme-value likelihood)
  abs_err <- abs(y[ok] - y_hat[ok])
  sae <- sum(w[ok] * abs_err)
  sumw <- sum(w[ok])
  
  # Use log(MAE) as base likelihood score (replaces log(RSS))
  base <- 0.5 * sumw * log(sae / sumw + eps)
  
  # 6. Compute final BIC score
  score <- if (score_type == "bic") {
    # EBIC: penalise parent count for high-dimensional complexity
    pen <- 0.5 * (log(k) + 2 * gamma * log(p)) * length(parents)
    base + pen
  } else {
    base + lambda * length(parents)
  }
  
  # Store sae as rss for backward compatibility with the greedy loop
  # (prevents errors if callers access fit$rss explicitly)
  list(score = score, rss = sae, sumw = sumw, coef = coefs)
}
# ------------------------------------------------------------------------------
# Cycle check: does a path exist from `from` to `to` in adj?
# adj[a, b] = TRUE means a -> b
# ------------------------------------------------------------------------------
has_path <- function(adj, from, to) {
  if (from == to) return(TRUE)
  p <- nrow(adj)
  seen <- rep(FALSE, p)
  q <- from
  seen[from] <- TRUE
  while (length(q) > 0) {
    v <- q[1]; q <- q[-1]
    nbrs <- which(adj[v, ])
    if (any(nbrs == to)) return(TRUE)
    newv <- nbrs[!seen[nbrs]]
    if (length(newv) > 0) { seen[newv] <- TRUE; q <- c(q, newv) }
  }
  FALSE
}

would_create_cycle <- function(adj, i, j) has_path(adj, from = j, to = i)

# ------------------------------------------------------------------------------
# Greedy forward-backward DAG search (add/delete edges)
#
# Z         : k_exc x p log-Pareto tail data
# S         : length k_exc proxy vector or NULL
# W         : k_exc x p weight matrix or NULL
# cand      : p x p logical, TRUE = edge i->j allowed to be considered
# forbid    : p x p logical, TRUE = edge i->j forbidden
# score_type: "bic" or "l0"
# indeg_cap : max in-degree per node
# start_adj : optional starting DAG (p x p logical)
# verbose   : print progress
# ------------------------------------------------------------------------------
greedy_tail_dag <- function(Z, S = NULL, W = NULL,
                            cand = NULL, forbid = NULL,
                            score_type = c("bic", "l0"), lambda = 0.0,
                            gamma = 10,
                            indeg_cap = 4,
                            start_adj = NULL,
                            max_iter = 10000,
                            tol = 1e-10,
                            verbose = FALSE) {
  score_type <- match.arg(score_type)
  p <- ncol(Z)
  
  if (is.null(cand))   cand   <- matrix(TRUE,  p, p)
  if (is.null(forbid)) forbid <- matrix(FALSE, p, p)
  diag(cand)   <- FALSE
  diag(forbid) <- TRUE
  
  adj <- if (is.null(start_adj)) matrix(FALSE, p, p) else {
    a <- start_adj; diag(a) <- FALSE; a
  }
  
  parents     <- lapply(1:p, function(j) which(adj[, j]))
  indeg       <- sapply(parents, length)
  node_sc     <- sapply(1:p, function(j)
    fit_node_score(Z, j, parents[[j]], S, W, score_type, lambda, gamma)$score)
  total_score <- sum(node_sc)
  if (verbose) cat("Init score:", total_score, "\n")
  
  iter     <- 0
  improved <- TRUE
  
  while (improved && iter < max_iter) {
    iter     <- iter + 1
    improved <- FALSE
    best_delta <- 0.0
    best_move  <- NULL
    
    # ------------------------------------------------------------------
    # ADD moves: i -> j
    # ------------------------------------------------------------------
    for (j in 1:p) {
      if (indeg[j] >= indeg_cap) next
      cand_i <- which(cand[, j] & !adj[, j] & !forbid[, j])
      for (i in cand_i) {
        if (would_create_cycle(adj, i, j)) next
        new_par <- c(parents[[j]], i)
        sc_new  <- fit_node_score(Z, j, new_par, S, W, score_type, lambda, gamma)$score
        delta   <- sc_new - node_sc[j]
        if (delta < best_delta - tol) {
          best_delta <- delta
          best_move  <- list(type = "add", i = i, j = j,
                             new_parents_j = new_par, new_score_j = sc_new)
        }
      }
    }
    
    # ------------------------------------------------------------------
    # DEL moves: remove i -> j
    # ------------------------------------------------------------------
    for (j in 1:p) {
      if (indeg[j] == 0) next
      for (i in parents[[j]]) {
        new_par <- setdiff(parents[[j]], i)
        sc_new  <- fit_node_score(Z, j, new_par, S, W, score_type, lambda, gamma)$score
        delta   <- sc_new - node_sc[j]
        if (delta < best_delta - tol) {
          best_delta <- delta
          best_move  <- list(type = "del", i = i, j = j,
                             new_parents_j = new_par, new_score_j = sc_new)
        }
      }
    }
    
    # ------------------------------------------------------------------
    # REVERSE moves: flip i -> j  to  j -> i
    # ------------------------------------------------------------------
    for (j in 1:p) {
      for (i in parents[[j]]) {
        # Check if reversing i->j to j->i would create a cycle
        adj_test        <- adj
        adj_test[i, j]  <- FALSE
        if (would_create_cycle(adj_test, j, i)) next
        
        # After reversal: i gains j as parent, j loses i
        if (indeg[i] >= indeg_cap) next          # i in-degree at cap
        if (forbid[j, i]) next                   # forbidden direction
        
        new_par_j <- setdiff(parents[[j]], i)    # j without i
        new_par_i <- c(parents[[i]], j)          # i gains j
        
        sc_new_j  <- fit_node_score(Z, j, new_par_j, S, W, score_type, lambda, gamma)$score
        sc_new_i  <- fit_node_score(Z, i, new_par_i, S, W, score_type, lambda, gamma)$score
        
        delta <- (sc_new_j + sc_new_i) - (node_sc[j] + node_sc[i])
        if (delta < best_delta - tol) {
          best_delta <- delta
          best_move  <- list(type = "rev", i = i, j = j,
                             new_parents_j = new_par_j, new_score_j = sc_new_j,
                             new_parents_i = new_par_i, new_score_i = sc_new_i)
        }
      }
    }
    
    # ------------------------------------------------------------------
    # Apply best move
    # ------------------------------------------------------------------
    if (!is.null(best_move)) {
      improved <- TRUE
      i <- best_move$i
      j <- best_move$j
      
      if (best_move$type == "add") {
        adj[i, j]    <- TRUE
        parents[[j]] <- best_move$new_parents_j
        indeg[j]     <- length(parents[[j]])
        node_sc[j]   <- best_move$new_score_j
        
      } else if (best_move$type == "del") {
        adj[i, j]    <- FALSE
        parents[[j]] <- best_move$new_parents_j
        indeg[j]     <- length(parents[[j]])
        node_sc[j]   <- best_move$new_score_j
        
      } else if (best_move$type == "rev") {
        adj[i, j]    <- FALSE
        adj[j, i]    <- TRUE
        parents[[j]] <- best_move$new_parents_j
        parents[[i]] <- best_move$new_parents_i
        indeg[j]     <- length(parents[[j]])
        indeg[i]     <- length(parents[[i]])
        node_sc[j]   <- best_move$new_score_j
        node_sc[i]   <- best_move$new_score_i
      }
      
      total_score <- sum(node_sc)
      if (verbose) cat(sprintf("[Iter %d] %s %d -> %d  delta=%.6g  total=%.6g\n",
                               iter, toupper(best_move$type), i, j,
                               best_delta, total_score))
    }
  }
  
  if (verbose) cat("Final score:", total_score, "  iters:", iter, "\n")
  list(adj = adj, parents = parents, node_scores = node_sc, total_score = total_score)
}
