#!/usr/bin/env Rscript
# ==============================================================================
# Scalings with thresholding (R/scalings.R) on exactly the data of the Table 1 and Table 2 cells:
# each cell regenerates the data with the seed and generate_data() call of its source script.
#   main    : ER1, ER2 (exp_revision_main.R), BA1 in-hub (cell set "ba1"), p in {50,100,200}, sigma = 0.2
#   struct  : near-tree (20% extra), SBM, BA1-out at p = 100 (exp_revision_struct.R)
#   struct_p: SBM, BA1-out at p in {50, 200} (exp_revision_struct_p.R)
#   tree_p  : near-tree at p in {50, 200} (exp_revision_struct_tree_p.R)
#   trees   : chain, polytree at p in {50,100,200} (exp_revision_trees.R)
#   ltheta  : ER2, BA1, theta in {Inf, 5, 2, 1}, p = 50, sigma = 0 (exp_revision_robust.R)
#   alpha   : ER2, BA1, alpha in {0.25, 0.5}, p = 50, sigma = 0 (exp_revision_robust.R)
# Output rows: method Scalings_delta<d> for the threshold grid of Kluppelberg and Krali (2026).
# Usage: Rscript exp_revision_scalings.R <block> <reps> <cores>, block in {table1, table2}
# ==============================================================================
suppressPackageStartupMessages({ library(parallel); library(igraph) })
root <- "/home/ubuntu/.openclaw/projects/S3ME"
source(file.path(root, "R/generators.R")); source(file.path(root, "R/eval_revision.R")); source(file.path(root, "R/scalings.R"))
args <- commandArgs(TRUE)
block <- if (length(args) >= 1) args[1] else "table1"
reps  <- if (length(args) >= 2) as.integer(args[2]) else 50
cores <- if (length(args) >= 3) as.integer(args[3]) else 4

mk <- function(...) data.frame(..., stringsAsFactors = FALSE)
struct_cells <- rbind(mk(structure = "near-tree", extra = c(0, 0.05, 0.10, 0.20)), mk(structure = "SBM", extra = 0),
                      mk(structure = "BA1-out", extra = 0))
structp_cells <- expand.grid(structure = c("SBM", "BA1-out"), p = c(50, 200), stringsAsFactors = FALSE)
treep_cells <- expand.grid(structure = "near-tree", p = c(50, 200), stringsAsFactors = FALSE)
trees_cells <- expand.grid(structure = c("chain", "polytree"), p = c(50, 100, 200), stringsAsFactors = FALSE)

cells <- if (block == "table1ba2") mk(src = "main", structure = "BA2", p = c(50, 100, 200), par = NA) else
  if (block == "table1") rbind(
  mk(src = "main", structure = "ER1", p = c(50, 100, 200), par = NA),
  mk(src = "main", structure = "ER2", p = c(50, 100, 200), par = NA),
  mk(src = "main", structure = "BA1", p = c(50, 100, 200), par = NA),
  mk(src = "struct", structure = c("near-tree", "SBM", "BA1-out"), p = 100, par = NA),
  mk(src = "struct_p", structure = c("SBM", "BA1-out", "SBM", "BA1-out"), p = c(50, 50, 200, 200), par = NA),
  mk(src = "tree_p", structure = "near-tree", p = c(50, 200), par = NA),
  mk(src = "trees", structure = rep(c("chain", "polytree"), 3), p = rep(c(50, 100, 200), each = 2), par = NA)
) else rbind(
  mk(src = "ltheta", structure = rep(c("ER2", "BA1"), 4), p = 50, par = rep(c(Inf, 5, 2, 1), each = 2)),
  mk(src = "alpha", structure = rep(c("ER2", "BA1"), 2), p = 50, par = rep(c(0.25, 0.5), each = 2)))

gen_data <- function(cell, rep) {
  s <- cell$structure; p <- cell$p
  switch(cell$src,
    main = {
      m <- as.integer(substr(s, 3, 3)); gr <- substr(s, 1, 2)
      seed <- 10000 * match(s, c("ER1", "ER2", "BA2", "BA1")) + 100 * p + rep
      d <- generate_data(n = 1000, p = p, graph = gr, edges_per_step = m, conf_targets = 0,
                         noise_sd = 0.2, link = "max", seed = seed); list(d = d, Tg = minimal_dag(d$W)) },
    struct = {
      ex <- if (s == "near-tree") 0.20 else 0
      seed <- 120000 + 1000 * match(paste(s, ex), paste(struct_cells$structure, struct_cells$extra)) + rep
      d <- generate_data(n = 1000, p = 100, graph = if (s == "SBM") "SBM" else "BA", edges_per_step = if (s == "SBM") 2 else 1,
                         conf_targets = 0, noise_sd = 0.2, extra_frac = ex, hub_direction = if (s == "BA1-out") "out" else "in",
                         seed = seed); list(d = d, Tg = minimal_dag(d$W)) },
    struct_p = {
      seed <- 130000 + 1000 * match(paste(s, p), paste(structp_cells$structure, structp_cells$p)) + rep
      d <- generate_data(n = 1000, p = p, graph = if (s == "SBM") "SBM" else "BA", edges_per_step = if (s == "SBM") 2 else 1,
                         conf_targets = 0, noise_sd = 0.2, extra_frac = 0, hub_direction = if (s == "SBM") "in" else "out",
                         seed = seed); list(d = d, Tg = minimal_dag(d$W)) },
    tree_p = {
      seed <- 140000 + 1000 * match(paste(s, p), paste(treep_cells$structure, treep_cells$p)) + rep
      d <- generate_data(n = 1000, p = p, graph = "BA", edges_per_step = 1, conf_targets = 0, noise_sd = 0.2,
                         extra_frac = 0.20, hub_direction = "in", seed = seed); list(d = d, Tg = minimal_dag(d$W)) },
    trees = {
      seed <- 170000 + 1000 * match(paste(s, p), paste(trees_cells$structure, trees_cells$p)) + rep
      d <- generate_data(n = 1000, p = p, graph = s, conf_targets = 0, noise_sd = 0.2, seed = seed)
      list(d = d, Tg = minimal_dag(d$W)) },
    ltheta = , alpha = {
      set <- cell$src; m <- as.integer(substr(s, 3, 3)); gr <- substr(s, 1, 2)
      seed <- 50000 + 10000 * match(set, c("thresh", "ltheta", "alpha", "conf", "proxy", "confmult")) +
              1000 * match(s, c("ER2", "BA1")) + rep
      theta <- if (set == "ltheta") cell$par else Inf; alpha <- if (set == "alpha") cell$par else 0
      d <- generate_data(n = 1000, p = p, graph = gr, edges_per_step = m, n_latent = 1, conf_targets = 0,
                         agg_theta = theta, edge_alpha = alpha, proxy_weight_range = c(0.6, 0.9), seed = seed,
                         conf_type = "maxlin")
      list(d = d, Tg = if (is.infinite(theta) && alpha == 0) minimal_dag(d$W) else d$true_dag * 1) })
}

one <- function(rep, cell) {
  g <- gen_data(cell, rep)
  r <- scalings_threshold(g$d$X)
  do.call(rbind, lapply(names(r$dags), function(nm)
    data.frame(cell, rep = rep, method = paste0("Scalings_", nm), t(metrics(g$Tg, r$dags[[nm]], 0 * r$dags[[nm]])),
               secs = r$time, n_gen = max(r$gen))))
}

outfile <- file.path(root, "results", sprintf("exp_revision_scalings_%s.csv", block)); res <- NULL
for (ci in seq_len(nrow(cells))) {
  cell <- cells[ci, ]
  rr <- mclapply(seq_len(reps), one, cell = cell, mc.cores = cores, mc.preschedule = FALSE)
  bad <- vapply(rr, function(x) !is.data.frame(x), TRUE)
  if (any(bad)) message("cell ", ci, ": ", sum(bad), " replicates failed: ", conditionMessage(attr(rr[[which(bad)[1]]], "condition")))
  res <- rbind(res, do.call(rbind, rr[!bad])); write.csv(res, outfile, row.names = FALSE)
  message(sprintf("[%s] scalings %s cell %d/%d done (%s %s p=%d)", format(Sys.time(), "%H:%M"), block, ci, nrow(cells),
                  cell$src, cell$structure, cell$p))
}
writeLines(capture.output(sessionInfo()), file.path(root, "results", sprintf("exp_revision_scalings_%s_sessionInfo.txt", block)))
