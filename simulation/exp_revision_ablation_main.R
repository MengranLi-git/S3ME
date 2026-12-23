#!/usr/bin/env Rscript
# Section D.4 ablation and D.5 path-penalty check (2026-11-13), on the data of the main design
# (common_exact_data.R), so that the full-method rows coincide with Table 1 (n = 1000, sigma = 0.2)
# and with Table S7 (n = 5000, sigma = 0).
#   n = 1000, sigma = 0.2: full S3ME / global tail event / lasso screen of the original submission,
#                          all with the same tail transform and threshold
#   n = 5000, sigma = 0  : full S3ME / no path penalty (tau = 0), same candidate set
# Graphs ER(2) and in-hub BA(1), p = 50.  Usage: Rscript exp_revision_ablation_main.R <reps> <cores>
suppressPackageStartupMessages({ library(parallel); library(igraph) })
root <- "/home/ubuntu/.openclaw/projects/S3ME"
for (f in c("R/generators.R", "R/s3me.R", "R/eval_revision.R", "simulation/common_exact_data.R")) source(file.path(root, f))
args <- commandArgs(TRUE); reps <- as.integer(args[1]); cores <- as.integer(args[2])
cells <- expand.grid(graph = c("ER2", "BA1"), n = c(1000, 5000), stringsAsFactors = FALSE)
cells$sigma <- ifelse(cells$n == 1000, 0.2, 0)

one <- function(rep, cell) {
  d <- main_data(cell$graph, rep, n = cell$n, sigma = cell$sigma); Tg <- target_of(d)
  tt <- tail_transform(d$X); Zc <- tt$Zc; tau <- 0.5 / (1 + log(tt$u))^2
  cand <- smooth_screen_fast(Zc)$cand
  row <- function(meth, A) data.frame(cell, rep = rep, method = meth, t(metrics(Tg, A)))
  out <- row("full", greedy_path_dag_fast(Zc, cand, tau)$adj)
  if (cell$n == 1000) {
    out <- rbind(out, row("full_reference_impl", greedy_path_dag(Zc, cand, tau)$adj))
    out <- rbind(out, row("global_event", greedy_path_dag(Zc, cand, tau, event = "global")$adj))
    source(file.path(root, "R/skeleton.R"), local = TRUE)
    sk <- run_skeleton(Zc, NULL, deg_cap = 10)$skel_bin > 0; diag(sk) <- FALSE; sk <- sk | t(sk)
    out <- rbind(out, row("lasso_screen", greedy_path_dag_fast(Zc, sk, tau)$adj))
  } else {
    out <- rbind(out, row("no_path_penalty", greedy_path_dag_fast(Zc, cand, 0)$adj))
  }
  out
}

outfile <- file.path(root, "results", "exp_revision_ablation_main.csv"); res <- NULL
for (ci in seq_len(nrow(cells))) {
  cell <- cells[ci, ]
  rr <- mclapply(seq_len(reps), one, cell = cell, mc.cores = cores, mc.preschedule = FALSE)
  bad <- vapply(rr, function(x) !is.data.frame(x), TRUE)
  if (any(bad)) message("cell ", ci, ": ", sum(bad), " replicates failed: ", conditionMessage(attr(rr[[which(bad)[1]]], "condition")))
  res <- rbind(res, do.call(rbind, rr[!bad])); write.csv(res, outfile, row.names = FALSE)
  message(sprintf("[%s] ablation cell %d/%d done", format(Sys.time(), "%H:%M"), ci, nrow(cells)))
}
