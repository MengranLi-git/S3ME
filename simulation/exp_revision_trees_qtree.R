#!/usr/bin/env Rscript
# QTree for the chain/polytree experiment (exp_revision_trees.R), same data and seeds; QTree needs the local Python setup.
suppressPackageStartupMessages({ library(parallel); library(igraph) })
root <- "/home/ubuntu/.openclaw/projects/S3ME"
source(file.path(root, "R/generators.R")); source(file.path(root, "R/eval_revision.R")); source(file.path(root, "R/baselines.R"))
cells <- expand.grid(structure = c("chain", "polytree"), p = c(50, 100, 200), stringsAsFactors = FALSE)
cells$sigma <- 0.2; cells$n <- 1000
one <- function(rep, cell) {
  seed <- 170000 + 1000 * match(paste(cell$structure, cell$p), paste(cells$structure, cells$p)) + rep
  d <- generate_data(n = cell$n, p = cell$p, graph = cell$structure, conf_targets = 0, noise_sd = cell$sigma, seed = seed)
  Tg <- minimal_dag(d$W); t0 <- Sys.time(); Aq <- qtree(d$X)
  data.frame(cell, rep = rep, method = "QTree", t(metrics(Tg, Aq, 0 * Aq)), secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}
res <- NULL
for (ci in seq_len(nrow(cells))) res <- rbind(res, do.call(rbind, mclapply(1:50, one, cell = cells[ci, ], mc.cores = 4)))
tr <- read.csv(file.path(root, "results", "exp_revision_trees.csv"))
write.csv(rbind(tr[tr$method != "QTree", ], res[names(tr)]), file.path(root, "results", "exp_revision_trees.csv"), row.names = FALSE)
