# ==============================================================================
# Data Generator: Max-linear SEM with latent confounders + proxy
#
# Returns:
#   X        : n x p observed data matrix
#   P        : n x (n_latent * n_proxies) proxy matrix
#   true_dag : p x p true DAG adjacency matrix
#   conf_adj : n_latent x p confounder-to-node adjacency matrix
#   U        : n x n_latent latent confounder matrix (if return_U = TRUE)
# ==============================================================================

suppressPackageStartupMessages(library(igraph))

generate_data <- function(
    n, p,
    graph             = c("BA", "ER"),
    edges_per_step    = 1,
    edge_prob         = 1.5 / p,
    n_latent          = max(1, floor(0.1 * p)),
    conf_targets      = 5,
    conf_weight_range = c(0.5, 0.8),
    n_proxies         = 1,
    proxy_weight_range = c(0.6, 0.9),
    edge_weight_range = c(0.6, 0.9),
    seed              = NULL,
    return_U          = TRUE
) {
  graph <- match.arg(graph)
  if (!is.null(seed)) set.seed(seed)

  rfrechet1 <- function(nr, nc) matrix(1 / runif(nr * nc), nr, nc)

  # 1) DAG over X
  if (graph == "BA") {
    dag <- igraph::sample_pa(n = p, power = 1, m = edges_per_step, directed = TRUE)
  } else {
    # Expected edges = edges_per_step * p; convert to per-candidate probability
    n_possible <- p * (p - 1) / 2
    ep <- min(edges_per_step * p / n_possible, 1)  # clamp to [0,1]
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
    edge_weights[true_dag == 1] <- runif(sum(true_dag),
                                         edge_weight_range[1],
                                         edge_weight_range[2])

  # 2) Latent confounders U and U -> X links
  U <- rfrechet1(n, n_latent)
  conf_adj <- matrix(0L, n_latent, p)
  conf_targets_eff <- min(conf_targets, p)
  for (l in 1:n_latent) {
    targets <- sample.int(p, size = conf_targets_eff, replace = FALSE)
    conf_adj[l, targets] <- 1L
  }
  conf_weights <- matrix(0, n_latent, p)
  conf_weights[conf_adj == 1] <- runif(sum(conf_adj),
                                       conf_weight_range[1],
                                       conf_weight_range[2])

  # 3) Observed proxies P: P_{lk} = max(proxy_weight_{lk} * U_l, eta_{lk})
  a_mat <- matrix(runif(n_latent * n_proxies,
                        proxy_weight_range[1],
                        proxy_weight_range[2]),
                  n_latent, n_proxies)
  eta   <- rfrechet1(n, n_latent * n_proxies)
  P     <- matrix(0, n, n_latent * n_proxies)
  for (l in 1:n_latent) for (k in 1:n_proxies) {
    col_id <- (l - 1) * n_proxies + k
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
