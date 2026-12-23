# ==============================================================================
# Order-constrained tail-risk score (control experiment, 2026-10-28).
# Same score and greedy search as greedy_path_dag_fast(), with node events built from the
# symmetric candidate set `cand`, but edge additions and reversals restricted to the directed
# mask `allow` (allow[i, j] = TRUE permits i -> j). With allow = cand & (i before j in an order),
# the score selects parent sets among the predecessors given by that order.
# ==============================================================================
greedy_path_dag_masked <- function(Zc, cand, allow, tau, gamma = 10, q0 = 0.05, S = NULL,
                                   max_iter = 10000) {
  p <- ncol(Zc); K <- nrow(Zc)
  rows <- .node_rows(Zc, cand); n_r <- lengths(rows)
  pen <- 0.5 * (log(K) + 2 * gamma * log(p)) * n_r / K
  if (any(pmax(0, 0.5 * tau * n_r - pen) > 0))
    stop("greedy_path_dag_masked: path penalty active; the masked search is implemented only for the fast case")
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
    for (i in which(allow[, j] & A[, j] == 0)) addD[i, j] <<- nsc(j, c(pa, i)) - node[j]
    for (i in pa) delD[i, j] <<- nsc(j, setdiff(pa, i)) - node[j]
  }
  for (j in seq_len(p)) refresh(j)
  for (iter in seq_len(max_iter)) {
    addOK <- allow & A == 0 & !t(R)                          # i -> j allowed if no path j ~> i
    P <- (A %*% R) > 0                                      # P[i, j]: path i -> k ~> j with k != j
    revOK <- A == 1 & !P & t(allow)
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

run_s3me_order <- function(X, ord, u = NULL, lambda_mult = 0.5, cap = 10, tau = NULL, gamma = 10, q0 = 0.05,
                           cand = NULL) {
  t0 <- Sys.time()
  tt <- tail_transform(X, u); Zc <- tt$Zc; p <- ncol(Zc)
  if (is.null(tau)) tau <- 0.5 / (1 + log(tt$u))^2
  if (is.null(cand)) cand <- smooth_screen_fast(Zc, lambda_mult, cap, NULL)$cand > 0
  pos <- match(seq_len(p), ord)
  allow <- cand & outer(pos, pos, "<")
  og <- greedy_path_dag_masked(Zc, cand, allow, tau, gamma, q0, NULL)
  list(dag = og$adj * 1, time = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}
