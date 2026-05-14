# ==============================================================================
# Data Generator: Max-linear SEM with latent confounders + proxy
#
# Returns:
#   X        : n x p observed data matrix
#   S        : length k_exc proxy adjustment variable (on tail rows)
#   idx_exc  : tail row indices (length k_exc)
#   true_dag : p x p true DAG adjacency matrix
#   conf_adj : q x p confounder-to-node adjacency matrix
# ==============================================================================

suppressPackageStartupMessages(library(igraph))

generate_data <- function(
    n, p,
    graph     = c("BA", "ER"),
    m         = 1,
    edge_prob = 1.5 / p,
    q         = max(1, floor(0.1 * p)),  # number of latent confounders
    conf_s    = 5,                        # nodes affected per confounder
    b_range   = c(0.5, 0.8),             # confounder -> X edge weights
    r_proxy   = 1,                        # proxies per confounder
    a_range   = c(0.6, 0.9),             # U -> P edge weights
    c_range   = c(0.6, 0.9),             # X -> X edge weights
    seed      = NULL,
    return_U = TRUE
) {
  graph <- match.arg(graph)
  if (!is.null(seed)) set.seed(seed)
  
  rfrechet1 <- function(nr, nc) matrix(1 / runif(nr * nc), nr, nc)
  
  # 1) DAG over X
  if (graph == "BA") {
    dag <- igraph::sample_pa(n = p, power = 1, m = m, directed = TRUE)
  } else {
    # Expected edges = m * p; convert to per-candidate connection probability
    n_possible <- p * (p - 1) / 2
    ep <- min(m * p / n_possible, 1)  # clamp to [0,1]
    ord <- sample.int(p)
    A <- matrix(0L, p, p)
    for (ii in 1:(p - 1)) for (jj in (ii + 1):p) {
      if (runif(1) < ep) A[ord[ii], ord[jj]] <- 1L
    }
    dag <- igraph::graph_from_adjacency_matrix(A, mode = "directed", diag = FALSE)
  }
  true_dag <- as.matrix(igraph::as_adjacency_matrix(dag, sparse = FALSE))
  
  edge_weights <- matrix(0, p, p)
  if (sum(true_dag) > 0)
    edge_weights[true_dag == 1] <- runif(sum(true_dag), c_range[1], c_range[2])
  
  # 2) Latent confounders U and U -> X links
  U <- rfrechet1(n, q)
  conf_adj <- matrix(0L, q, p)
  conf_s_eff <- min(conf_s, p)
  for (l in 1:q) {
    targets <- sample.int(p, size = conf_s_eff, replace = FALSE)
    conf_adj[l, targets] <- 1L
  }
  conf_weights <- matrix(0, q, p)
  conf_weights[conf_adj == 1] <- runif(sum(conf_adj), b_range[1], b_range[2])
  
  # 3) Observed proxies P: P_{lk} = max(a_{lk} * U_l, eta_{lk})
  a_mat <- matrix(runif(q * r_proxy, a_range[1], a_range[2]), q, r_proxy)
  eta   <- rfrechet1(n, q * r_proxy)
  P     <- matrix(0, n, q * r_proxy)
  for (l in 1:q) for (k in 1:r_proxy) {
    col_id <- (l - 1) * r_proxy + k
    P[, col_id] <- pmax(a_mat[l, k] * U[, l], eta[, col_id])
  }
  
  # 4) Simulate X in topological order
  eps <- rfrechet1(n, p)
  X   <- matrix(0, n, p)
  topo_order <- as.integer(igraph::topo_sort(dag, mode = "out"))
  for (j in topo_order) {
    xj <- eps[, j]
    for (pa in which(true_dag[, j] == 1))
      xj <- pmax(xj, edge_weights[pa, j] * X[, pa])
    for (l in which(conf_adj[, j] == 1))
      xj <- pmax(xj, conf_weights[l, j] * U[, l])
    X[, j] <- xj
  }
  
  out <- list(X = X, P = P, true_dag = true_dag, conf_adj = conf_adj)
  if (return_U) out$U <- U
  out
}
