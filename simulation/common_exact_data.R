# Common data for the p = 50 settings of Supplemental Section D (2026-11-12).
# main_data() reproduces the generator call and seeds of exp_revision_main.R (graphs ER1, ER2, BA2, BA1),
# so the exact-model (sigma = 0) and sigma = 0.2 cells coincide with the main simulation design.
# Departures (sigma, l_theta aggregation, nonlinear transmission) and other n reuse the same seeds.
main_data <- function(graph, rep, n = 1000, sigma = 0, theta = Inf, alpha = 0, p = 50) {
  m <- as.integer(substr(graph, 3, 3)); gr <- substr(graph, 1, 2)
  seed <- 10000 * match(graph, c("ER1", "ER2", "BA2", "BA1")) + 100 * p + rep
  if (is.infinite(theta) && alpha == 0)
    return(generate_data(n = n, p = p, graph = gr, edges_per_step = m, conf_targets = 0,
                         noise_sd = sigma, link = "max", seed = seed))
  generate_data(n = n, p = p, graph = gr, edges_per_step = m, conf_targets = 0, noise_sd = sigma,
                link = "max", agg_theta = theta, edge_alpha = alpha, seed = seed)
}
# Evaluation target: minimum max-linear DAG for max-linear data (theta = Inf, alpha = 0, with or
# without propagating noise); the generating DAG when aggregation or transmission is changed.
target_of <- function(d, theta = Inf, alpha = 0)
  if (is.infinite(theta) && alpha == 0) minimal_dag(d$W) else d$true_dag * 1
