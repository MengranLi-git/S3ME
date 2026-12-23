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
    graph             = c("BA", "ER", "SBM", "chain", "polytree"),
    edges_per_step    = 1,
    edge_prob         = 1.5 / p,
    n_latent          = max(1, floor(0.1 * p)),
    conf_targets      = 5,
    conf_weight_range = c(0.5, 0.8),
    n_proxies         = 1,
    proxy_weight_range = c(0.6, 0.9),
    edge_weight_range = c(0.6, 0.9),
    seed              = NULL,
    return_U          = TRUE,
    noise_sd          = 0,       # multiplicative noise X_j <- X_j * exp(N(0, noise_sd^2)), propagating
    link              = c("max", "sum"),  # "sum": X_j = eps_j + sum_pa c X_pa (non-max-linear)
    agg_theta         = Inf,     # l_theta aggregation of all inputs (Inf = max); editor M1
    edge_alpha        = 0,       # edge transmission x -> x (1 + alpha log(1 + x)); editor M2
    conf_type         = c("maxlin", "mult"), # "mult": X_j <- X_j * exp(b_lj G_l), G_l ~ N(0, 1)
    sbm_blocks        = 5,       # SBM: number of equal-size communities
    sbm_ratio         = 10,      # SBM: within-community / between-community edge probability
    extra_frac        = 0,       # add round(extra_frac * p) random edges consistent with the order
    hub_direction     = c("in", "out")  # BA: "in" = edges new -> old (hubs have many parents, default);
                                        #     "out" = reversed (hubs have many children)
) {
  hub_direction <- match.arg(hub_direction)
  conf_type <- match.arg(conf_type)
  link <- match.arg(link)
  graph <- match.arg(graph)
  if (!is.null(seed)) set.seed(seed)

  rfrechet1 <- function(nr, nc) matrix(1 / runif(nr * nc), nr, nc)

  # 1) DAG over X
  if (graph == "BA") {
    dag <- igraph::sample_pa(n = p, power = 1, m = edges_per_step, directed = TRUE)
    if (hub_direction == "out") dag <- igraph::reverse_edges(dag)
  } else if (graph == "chain") {
    # directed path through a random permutation of the nodes
    ord <- sample.int(p); A <- matrix(0L, p, p)
    for (ii in 1:(p - 1)) A[ord[ii], ord[ii + 1]] <- 1L
    dag <- igraph::graph_from_adjacency_matrix(A, mode = "directed", diag = FALSE)
  } else if (graph == "polytree") {
    # uniform random spanning tree, each edge oriented independently at random:
    # a tree with both converging and diverging connections (any orientation of a tree is acyclic)
    tr <- igraph::sample_tree(p, directed = FALSE)
    el <- igraph::as_edgelist(tr, names = FALSE); A <- matrix(0L, p, p)
    for (e in seq_len(nrow(el))) {
      if (runif(1) < 0.5) A[el[e, 1], el[e, 2]] <- 1L else A[el[e, 2], el[e, 1]] <- 1L
    }
    dag <- igraph::graph_from_adjacency_matrix(A, mode = "directed", diag = FALSE)
  } else if (graph == "SBM") {
    # random order; within-community pairs are sbm_ratio times as likely; expected edges_per_step * p edges
    ord <- sample.int(p); blk <- sample(rep(seq_len(sbm_blocks), length.out = p))
    same <- outer(blk, blk, "==")
    n_in <- sum(same[upper.tri(same)]); n_out <- p * (p - 1) / 2 - n_in
    p_out <- min(edges_per_step * p / (sbm_ratio * n_in + n_out), 1); p_in <- min(sbm_ratio * p_out, 1)
    A <- matrix(0L, p, p)
    for (ii in 1:(p - 1)) for (jj in (ii + 1):p) {
      a <- ord[ii]; b <- ord[jj]
      if (runif(1) < (if (blk[a] == blk[b]) p_in else p_out)) A[a, b] <- 1L
    }
    dag <- igraph::graph_from_adjacency_matrix(A, mode = "directed", diag = FALSE)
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
  if (extra_frac > 0) {                                       # near-tree etc.: extra edges along the order
    pos <- match(seq_len(p), as.integer(igraph::topo_sort(dag, mode = "out")))
    k <- round(extra_frac * p); added <- 0
    while (added < k) {
      uv <- sample.int(p, 2); u <- uv[which.min(pos[uv])]; v <- uv[which.max(pos[uv])]
      if (true_dag[u, v] == 0) { true_dag[u, v] <- 1; added <- added + 1 }
    }
    dag <- igraph::graph_from_adjacency_matrix(true_dag, mode = "directed", diag = FALSE)
  }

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
  if (conf_type == "mult") Gm <- matrix(rnorm(n * n_latent), n, n_latent)
  X   <- matrix(0, n, p)
  topo_order <- as.integer(igraph::topo_sort(dag, mode = "out"))
  for (j in topo_order) {
    Tr <- function(x) if (edge_alpha > 0) x * (1 + edge_alpha * log1p(x)) else x
    if (is.finite(agg_theta)) {
      acc <- eps[, j]^agg_theta
      for (pa in which(true_dag[, j] == 1)) acc <- acc + Tr(edge_weights[pa, j] * X[, pa])^agg_theta
      for (l in which(conf_adj[, j] == 1)) acc <- acc + Tr(conf_weights[l, j] * U[, l])^agg_theta
      xj <- acc^(1 / agg_theta)
    } else {
      xj <- eps[, j]
      for (pa in which(true_dag[, j] == 1))
        xj <- if (link == "sum") xj + Tr(edge_weights[pa, j] * X[, pa]) else pmax(xj, Tr(edge_weights[pa, j] * X[, pa]))
      if (conf_type == "maxlin") for (l in which(conf_adj[, j] == 1))
        xj <- pmax(xj, Tr(conf_weights[l, j] * U[, l]))
    }
    if (conf_type == "mult") for (l in which(conf_adj[, j] == 1))
      xj <- xj * exp(conf_weights[l, j] * Gm[, l])
    X[, j] <- if (noise_sd > 0) xj * exp(rnorm(n, 0, noise_sd)) else xj
  }

  out <- list(X = X, P = P, true_dag = true_dag, conf_adj = conf_adj, W = edge_weights)
  if (return_U) out$U <- U
  out
}

# ------------------------------------------------------------------------------
# Minimal max-linear DAG: drop every edge i -> j whose weight does not strictly
# exceed the largest product of weights over the other directed paths i ~> j.
# W[i, j] > 0 is the weight of i -> j.
# ------------------------------------------------------------------------------
minimal_dag <- function(W) {
  p <- nrow(W); G <- (W > 0) * 1
  ord <- as.integer(igraph::topo_sort(igraph::graph_from_adjacency_matrix(G, mode = "directed"), mode = "out"))
  M <- G
  for (i in seq_len(p)) {
    ch <- which(G[i, ] == 1); if (!length(ch)) next
    for (j in ch) {
      # best product from i to every node, avoiding the edge i -> j
      best <- rep(0, p); best[i] <- 1
      for (v in ord) if (best[v] > 0) for (w in which(G[v, ] == 1)) {
        if (v == i && w == j) next
        best[w] <- max(best[w], best[v] * W[v, w])
      }
      if (W[i, j] <= best[j] * (1 + 1e-12)) M[i, j] <- 0
    }
  }
  M
}
