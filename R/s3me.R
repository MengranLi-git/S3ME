# ==============================================================================
# S3ME (revised method, JASA revision 2026-10)
#
#   tail_transform(X, u)                 rank Pareto margins, global tail event
#   smooth_screen(Zc, lambda_mult, cap)  stage 1: non-negative smooth-envelope screen
#   node_score(...)                      node-event log-risk score of one node
#   greedy_path_dag(Zc, cand, tau, ...)  stage 2: greedy add/delete/reverse with the
#                                        path-dependent penalty
#   run_s3me(X, ...)                     single entry point
#
# Defaults follow Section 3 of the revised manuscript:
#   u_n = n^0.3 (k = n^0.7), lambda = 0.5 * 2 sqrt(log p / K), cap = 10 (OR rule),
#   offsets at level q0 = 0.05, row-scaled EBIC with gamma = 10,
#   tau_n = 0.5 / (1 + log u_n)^2.
# ==============================================================================

# ---- tail transform -----------------------------------------------------------
# Returns Zc = log(Y / u) on the rows of the global event {max_m Y_m > u}.
# event_cols: columns whose exceedances define the global event (default: all). Root-only
# nodes are never scored as children, so run_s3me() leaves them out of the event.
tail_transform <- function(X, u = NULL, event_cols = NULL) {
  X <- as.matrix(X); n <- nrow(X)
  if (is.null(u)) u <- n^0.3
  if (is.null(event_cols)) event_cols <- seq_len(ncol(X))
  Y <- apply(X, 2, function(x) n / (n + 1 - rank(x, ties.method = "average")))
  rows <- which(apply(Y[, event_cols, drop = FALSE], 1, max) > u)
  list(Zc = log(Y[rows, , drop = FALSE] / u), rows = rows, u = u, n = n)
}

# ---- stage 1 --------------------------------------------------------------------
# min_{w >= 0} (1/2K) sum (Z_j - log(w_0 + sum_m w_m e^{Z_m}))^2 + lambda sum_m w_m,
# columns RMS-scaled (penalty lambda * s_m in original coordinates).
# S: optional proxy columns (unpenalised).
.smooth_fit <- function(Zc, j, lambda, S = NULL, max_iter = 500, tol = 1e-7) {
  K <- nrow(Zc); z <- Zc[, j]
  nS <- if (is.null(S)) 0 else NCOL(S)
  A <- cbind(1, if (nS) exp(as.matrix(S)), exp(Zc[, -j, drop = FALSE]))
  pen <- c(0, rep(0, nS), rep(lambda, ncol(Zc) - 1))
  sc <- sqrt(colMeans(A^2)); A <- sweep(A, 2, sc, "/")
  w <- c(exp(median(z)) * sc[1], rep(1e-8, ncol(A) - 1))
  fs <- function(w) { r <- z - log(pmax(A %*% w, 1e-12)); sum(r^2) / (2 * K) }
  f <- fs(w); step <- 1; Fold <- f + sum(pen * w)
  for (it in seq_len(max_iter)) {
    eta <- as.vector(pmax(A %*% w, 1e-12))
    g <- -as.vector(crossprod(A, (z - log(eta)) / eta)) / K
    repeat {
      w_new <- pmax(w - step * (g + pen), 0); d <- w_new - w; f_new <- fs(w_new)
      if (f_new <= f + sum(g * d) + sum(d^2) / (2 * step) || step < 1e-12) break
      step <- step / 2
    }
    w <- w_new; f <- f_new; Fn <- f + sum(pen * w)
    if (abs(Fold - Fn) < tol * (1 + abs(Fold))) break
    Fold <- Fn; step <- step * 1.5
  }
  w[-seq_len(1 + nS)]
}

# Returns the symmetric candidate matrix (OR rule) and the weight matrix W[j, m].
smooth_screen <- function(Zc, lambda_mult = 0.5, cap = 10, S = NULL, roots = integer(0)) {
  p <- ncol(Zc); K <- nrow(Zc)
  lambda <- lambda_mult * 2 * sqrt(log(p) / K)
  W <- matrix(0, p, p)
  for (j in setdiff(seq_len(p), roots)) W[j, -j] <- .smooth_fit(Zc, j, lambda, S)
  for (j in seq_len(p)) if (sum(W[j, ] > 0) > cap)
    W[j, rank(-W[j, ], ties.method = "first") > cap] <- 0
  cand <- (W > 0) | t(W > 0); diag(cand) <- FALSE
  list(cand = cand, W = W, lambda = lambda)
}

# ---- stage 2 --------------------------------------------------------------------
# Node event of j: rows where some member of N[j] = cand[j, ] + j exceeds u.
.node_rows <- function(Zc, cand) {
  lapply(seq_len(ncol(Zc)), function(j)
    which(apply(Zc[, c(j, which(cand[j, ])), drop = FALSE] > 0, 1, any)))
}

# 0.5 n_r log(SAE / n_r) + pen_j |pa|, offsets at level q0 on the node event.
node_score <- function(Zc, j, parents, rows, pen_j, q0 = 0.05, S = NULL) {
  n_r <- length(rows)
  if (n_r < 5) return(Inf)
  y <- Zc[rows, j]
  preds <- lapply(parents, function(i) Zc[rows, i])
  if (!is.null(S)) { S <- as.matrix(S); preds <- c(preds, lapply(seq_len(ncol(S)), function(l) S[rows, l])) }
  fit <- rep(unname(quantile(y, q0)), n_r)
  for (x in preds) fit <- pmax(fit, x + unname(quantile(y - x, q0)))
  0.5 * n_r * log(sum(abs(y - fit)) / n_r + 1e-12) + pen_j * length(parents)
}

.closure <- function(A) {
  R <- A > 0
  repeat { R2 <- R | ((R %*% R) > 0); if (all(R2 == R)) return(R2); R <- R2 }
}

# Is there a directed path from a to b in A (BFS)?
.reach <- function(A, a, b) {
  seen <- logical(nrow(A)); stack <- a; seen[a] <- TRUE
  while (length(stack)) {
    v <- stack[length(stack)]; stack <- stack[-length(stack)]
    for (w in which(A[v, ] > 0)) {
      if (w == b) return(TRUE)
      if (!seen[w]) { seen[w] <- TRUE; stack <- c(stack, w) }
    }
  }
  FALSE
}

# Greedy add / delete / reverse from the empty graph, best improvement.
# An edge i -> j that duplicates another directed path i ~> j costs
# max(pen_j, tau n_r(j) / 2) instead of pen_j. When tau n_r / 2 <= pen_j for every
# node (e.g. small n), the path part is inactive and is skipped.
# roots: root-only nodes (e.g. an observed exogenous shock); they may send edges but never
# receive one, so additions into them and reversals that would point into them are excluded.
# outdeg_cap: maximal number of children per node (1 = every node has at most one child, as
# in a river network, where flow merges but never splits); moves exceeding it are excluded.
greedy_path_dag <- function(Zc, cand, tau, gamma = 10, q0 = 0.05, S = NULL,
                            indeg_cap = Inf, max_iter = 10000, event = c("node", "global"),
                            roots = integer(0), outdeg_cap = Inf) {
  p <- ncol(Zc); K <- nrow(Zc); event <- match.arg(event)
  rows <- if (event == "node") .node_rows(Zc, cand) else rep(list(seq_len(K)), p)   # "global": ablation only
  cand <- cand & !(seq_len(p) %in% roots)[col(cand)]     # cand[i, j] usable as i -> j only if j is not a root
  n_r <- lengths(rows)
  pen <- 0.5 * (log(K) + 2 * gamma * log(p)) * n_r / K
  xp <- pmax(0, 0.5 * tau * n_r - pen)              # extra cost of a duplicating edge
  path_on <- any(xp > 0)
  cache <- new.env(hash = TRUE)
  nsc <- function(j, pa) {
    key <- paste(j, paste(sort(pa), collapse = ","))
    v <- cache[[key]]
    if (is.null(v)) { v <- node_score(Zc, j, pa, rows[[j]], pen[j], q0, S); assign(key, v, envir = cache) }
    v
  }
  extra <- function(A, R) { SC <- (A > 0) & ((A %*% R) > 0); sum(xp[col(SC)[SC]]) }
  idx <- seq_len(p)
  A <- matrix(0, p, p); R <- matrix(FALSE, p, p)
  node <- vapply(idx, function(j) nsc(j, integer(0)), 0); ep <- 0
  for (iter in seq_len(max_iter)) {
    best <- -1e-10; mv <- NULL
    for (j in idx) {
      pa <- which(A[, j] == 1)
      if (length(pa) < indeg_cap) for (i in which(cand[, j] & A[, j] == 0 & rowSums(A) < outdeg_cap)) if (!R[j, i]) {
        d <- nsc(j, c(pa, i)) - node[j]
        if (path_on) {
          B <- A; B[i, j] <- 1
          RB <- R | outer(idx %in% c(i, which(R[, i])), idx %in% c(j, which(R[j, ])), "&")
          d <- d + extra(B, RB) - ep
        }
        if (d < best) { best <- d; mv <- list(type = "add", i = i, j = j) }
      }
      for (i in pa) {
        d <- nsc(j, setdiff(pa, i)) - node[j]
        if (path_on) { B <- A; B[i, j] <- 0; d <- d + extra(B, .closure(B)) - ep }
        if (d < best) { best <- d; mv <- list(type = "del", i = i, j = j) }
        if (cand[j, i] && sum(A[, i]) < indeg_cap && sum(A[j, ]) < outdeg_cap) {     # cand[j, i]: j -> i allowed (i not a root)
          B <- A; B[i, j] <- 0
          if (!.reach(B, i, j)) {                     # reversing keeps the graph acyclic
            d <- nsc(j, setdiff(pa, i)) + nsc(i, c(which(A[, i] == 1), j)) - node[j] - node[i]
            if (path_on) { B[j, i] <- 1; d <- d + extra(B, .closure(B)) - ep }
            if (d < best) { best <- d; mv <- list(type = "rev", i = i, j = j) }
          }
        }
      }
    }
    if (is.null(mv)) break
    i <- mv$i; j <- mv$j
    if (mv$type == "add") {
      A[i, j] <- 1
      R <- R | outer(idx %in% c(i, which(R[, i])), idx %in% c(j, which(R[j, ])), "&")
      node[j] <- nsc(j, which(A[, j] == 1))
    } else {
      A[i, j] <- 0; if (mv$type == "rev") A[j, i] <- 1
      R <- .closure(A)
      node[j] <- nsc(j, which(A[, j] == 1)); node[i] <- nsc(i, which(A[, i] == 1))
    }
    ep <- if (path_on) extra(A, R) else 0
  }
  list(adj = A, score = sum(node) + ep, n_r = n_r, iter = iter, path_active = path_on)
}

# Objective of greedy_path_dag() evaluated at a given DAG A (A[i, j] = 1 for i -> j).
score_graph <- function(Zc, cand, A, tau, gamma = 10, q0 = 0.05, S = NULL) {
  p <- ncol(Zc); K <- nrow(Zc)
  rows <- .node_rows(Zc, cand); n_r <- lengths(rows)
  pen <- 0.5 * (log(K) + 2 * gamma * log(p)) * n_r / K
  xp <- pmax(0, 0.5 * tau * n_r - pen)
  fit <- sum(vapply(seq_len(p), function(j) node_score(Zc, j, which(A[, j] > 0), rows[[j]], pen[j], q0, S), 0))
  R <- .closure(A); SC <- (A > 0) & ((A %*% R) > 0)
  fit + sum(xp[col(SC)[SC]])
}

# ---- entry point ----------------------------------------------------------------
# P:         observed proxies (n x L; large values = stress), rank-transformed like the nodes
#            and added as unpenalised predictors in both stages (every column in both stages).
# use_proxy: add the derived proxy S (scaled count of exceedances per row) as an
#            unpenalised predictor in both stages (optional extension, Section 3).
# roots:     column indices of X treated as root-only graph nodes (e.g. an observed
#            exogenous shock): ordinary penalised nodes that can send but not receive edges.
# outdeg_cap: maximal number of children per node in stage 2 (Inf = unrestricted; 1 for
#            river networks, where each gauge has at most one downstream neighbour).
run_s3me <- function(X, u = NULL, lambda_mult = 0.5, cap = 10, tau = NULL,
                     gamma = 10, q0 = 0.05, use_proxy = FALSE, P = NULL, roots = integer(0),
                     outdeg_cap = Inf) {
  t0 <- Sys.time()
  tt <- tail_transform(X, u, setdiff(seq_len(ncol(X)), roots)); Zc <- tt$Zc; p <- ncol(Zc)
  if (is.null(tau)) tau <- 0.5 / (1 + log(tt$u))^2
  S <- NULL
  if (!is.null(P)) {                                   # observed proxies: same rank transform as the nodes,
    P <- as.matrix(P); n <- nrow(P)                    # Z^P_l = log(Yhat^P_l) - log(u) (Supplement E.1)
    S <- log(apply(P, 2, function(x) n / (n + 1 - rank(x, ties.method = "average"))) / tt$u)[tt$rows, , drop = FALSE]
  }
  else if (use_proxy) { s <- rowSums(Zc > 0); if (sd(s) > 0) S <- as.numeric(scale(s)) }
  if (nrow(Zc) < 10) {
    warning("run_s3me: fewer than 10 tail rows; returning the empty graph.")
    return(list(skel_bin = matrix(0, p, p), dag = matrix(0, p, p), time = 0))
  }
  sc <- smooth_screen_fast(Zc, lambda_mult, cap, S, roots)
  og <- greedy_path_dag_fast(Zc, sc$cand, tau, gamma, q0, S, roots = roots, outdeg_cap = outdeg_cap)
  list(skel_bin = sc$cand * 1, dag = og$adj * 1, W = sc$W,
       settings = list(u = tt$u, K = nrow(Zc), lambda = sc$lambda, tau = tau, gamma = gamma, q0 = q0,
                       cap = cap, proxy = !is.null(S), roots = roots, outdeg_cap = outdeg_cap),
       time = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}

# ==============================================================================
# Fast implementations (2026-10-11). Same objective, same per-node iterations.
# ==============================================================================

# Stage 1 for all nodes at once: the p fits share the design A = [1, e^Z]; column j of the
# weight matrix W holds node j's coefficients (its own column is fixed at zero). Each
# column keeps its own step size, backtracking and stopping rule, so the iterates follow
# the per-node algorithm of .smooth_fit(); only the matrix products are batched.
.smooth_fit_all <- function(Zc, lambda, S = NULL, max_iter = 500, tol = 1e-7) {
  K <- nrow(Zc); p <- ncol(Zc); nS <- if (is.null(S)) 0 else NCOL(S)
  A <- cbind(1, if (nS) exp(as.matrix(S)), exp(Zc))
  sc <- sqrt(colMeans(A^2)); A <- sweep(A, 2, sc, "/")
  q <- ncol(A); pred <- (1 + nS) + seq_len(p)               # rows of W for the predictors
  pen <- c(0, rep(0, nS), rep(lambda, p))
  mask <- matrix(TRUE, q, p); mask[cbind(pred, seq_len(p))] <- FALSE   # node j cannot use itself
  W <- matrix(0, q, p); W[mask] <- 1e-8
  W[1, ] <- exp(apply(Zc, 2, median)) * sc[1]
  fcol <- function(W, cols) { E <- pmax(A %*% W[, cols, drop = FALSE], 1e-12)
    colSums((Zc[, cols, drop = FALSE] - log(E))^2) / (2 * K) }
  f <- fcol(W, seq_len(p)); step <- rep(1, p); Fold <- f + colSums(pen * W)
  active <- seq_len(p)
  for (it in seq_len(max_iter)) {
    if (!length(active)) break
    E <- pmax(A %*% W[, active, drop = FALSE], 1e-12)
    G <- -crossprod(A, (Zc[, active, drop = FALSE] - log(E)) / E) / K
    Wa <- W[, active, drop = FALSE]; Ma <- mask[, active, drop = FALSE]
    todo <- seq_along(active); Wnew <- Wa; fnew <- f[active]
    repeat {                                                # per-column backtracking
      cols <- active[todo]
      prop <- pmax(Wa[, todo, drop = FALSE] - sweep(G[, todo, drop = FALSE] + pen, 2, step[cols], "*"), 0) * Ma[, todo, drop = FALSE]
      d <- prop - Wa[, todo, drop = FALSE]
      fp <- { E2 <- pmax(A %*% prop, 1e-12); colSums((Zc[, cols, drop = FALSE] - log(E2))^2) / (2 * K) }
      ok <- fp <= f[cols] + colSums(G[, todo, drop = FALSE] * d) + colSums(d^2) / (2 * step[cols]) | step[cols] < 1e-12
      Wnew[, todo[ok]] <- prop[, ok, drop = FALSE]; fnew[todo[ok]] <- fp[ok]
      todo <- todo[!ok]; if (!length(todo)) break
      step[active[todo]] <- step[active[todo]] / 2
    }
    W[, active] <- Wnew; f[active] <- fnew
    Fn <- f[active] + colSums(pen * Wnew)
    done <- abs(Fold[active] - Fn) < tol * (1 + abs(Fold[active]))
    Fold[active] <- Fn; step[active[!done]] <- step[active[!done]] * 1.5
    active <- active[!done]
  }
  Wout <- t(W[pred, , drop = FALSE])                        # Wout[j, m]: weight of m in node j's fit
  diag(Wout) <- 0
  Wout
}

smooth_screen_fast <- function(Zc, lambda_mult = 0.5, cap = 10, S = NULL, roots = integer(0)) {
  p <- ncol(Zc); K <- nrow(Zc)
  lambda <- lambda_mult * 2 * sqrt(log(p) / K)
  W <- .smooth_fit_all(Zc, lambda, S)
  W[roots, ] <- 0                                   # root-only nodes are not regressed on others
  for (j in seq_len(p)) if (sum(W[j, ] > 0) > cap)
    W[j, rank(-W[j, ], ties.method = "first") > cap] <- 0
  cand <- (W > 0) | t(W > 0); diag(cand) <- FALSE
  list(cand = cand, W = W, lambda = lambda)
}

# Stage 2 with local updates. The moves and their score changes are those of
# greedy_path_dag(); the change of an addition or deletion at node j depends only on j's
# parent set, so it is recomputed only for nodes whose parents changed. Acyclicity of all
# additions and reversals is checked with matrix products once per iteration.
# When the path penalty is active the full scan of greedy_path_dag() is used.
greedy_path_dag_fast <- function(Zc, cand, tau, gamma = 10, q0 = 0.05, S = NULL,
                                 max_iter = 10000, roots = integer(0), outdeg_cap = Inf) {
  p <- ncol(Zc); K <- nrow(Zc)
  rows <- .node_rows(Zc, cand); n_r <- lengths(rows)     # node events use the symmetric skeleton
  pen <- 0.5 * (log(K) + 2 * gamma * log(p)) * n_r / K
  if (any(pmax(0, 0.5 * tau * n_r - pen) > 0))
    return(greedy_path_dag(Zc, cand, tau, gamma, q0, S, max_iter = max_iter, roots = roots,
                           outdeg_cap = outdeg_cap))
  cand <- cand & !(seq_len(p) %in% roots)[col(cand)]     # directed: no edge into a root
  cache <- new.env(hash = TRUE)
  nsc <- function(j, pa) {
    key <- paste(j, paste(sort(pa), collapse = ","))
    v <- cache[[key]]
    if (is.null(v)) { v <- node_score(Zc, j, pa, rows[[j]], pen[j], q0, S); assign(key, v, envir = cache) }
    v
  }
  A <- matrix(0, p, p); R <- matrix(FALSE, p, p)
  node <- vapply(seq_len(p), function(j) nsc(j, integer(0)), 0)
  addD <- matrix(Inf, p, p); delD <- matrix(Inf, p, p)    # addD[i, j]: change at j from adding i -> j
  refresh <- function(j) {
    pa <- which(A[, j] == 1)
    addD[, j] <<- Inf; delD[, j] <<- Inf
    for (i in which(cand[, j] & A[, j] == 0)) addD[i, j] <<- nsc(j, c(pa, i)) - node[j]
    for (i in pa) delD[i, j] <<- nsc(j, setdiff(pa, i)) - node[j]
  }
  for (j in seq_len(p)) refresh(j)
  for (iter in seq_len(max_iter)) {
    room <- rowSums(A) < outdeg_cap                          # room[i]: i may gain a child
    addOK <- cand & A == 0 & !t(R) & room                   # i -> j allowed if no path j ~> i
    P <- (A %*% R) > 0                                      # P[i, j]: path i -> k ~> j with k != j
    revOK <- A == 1 & !P & t(cand) & matrix(room, p, p, byrow = TRUE)   # j gains child i
    cands <- list(add = ifelse(addOK, addD, Inf), del = ifelse(A == 1, delD, Inf),
                  rev = ifelse(revOK, delD + t(addD), Inf))
    best <- vapply(cands, min, 0)
    if (min(best) >= -1e-10) break
    ty <- names(best)[which.min(best)]
    # ties are broken in the scan order of greedy_path_dag(): by column j, then row i
    ij <- which(cands[[ty]] == min(best), arr.ind = TRUE); ij <- ij[order(ij[, 2], ij[, 1]), , drop = FALSE][1, ]
    i <- ij[1]; j <- ij[2]
    if (ty == "add") {
      A[i, j] <- 1
      R <- R | outer(seq_len(p) %in% c(i, which(R[, i])), seq_len(p) %in% c(j, which(R[j, ])), "&")
      node[j] <- nsc(j, which(A[, j] == 1)); refresh(j)
    } else {
      A[i, j] <- 0; if (ty == "rev") A[j, i] <- 1
      R <- .closure(A)
      node[j] <- nsc(j, which(A[, j] == 1)); node[i] <- nsc(i, which(A[, i] == 1))
      refresh(j); refresh(i)
    }
  }
  list(adj = A, score = sum(node), n_r = n_r, iter = iter, path_active = FALSE)
}
