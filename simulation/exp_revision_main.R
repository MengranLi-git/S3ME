#!/usr/bin/env Rscript
# ==============================================================================
# Main simulation of the revised manuscript (Section 5).
#
# Data: recursive max-linear model, no latent confounding; graphs ER(1), ER(2),
#       BA(2); multiplicative noise X_j <- X_j exp(N(0, sigma^2)) propagating
#       downstream, sigma in {0, 0.2}; robustness: additive ("sum") propagation.
# Target: the minimal max-linear DAG (edges not dominated by another path); for
#         the sum link, the true DAG.
# Methods:
#   S3ME : run_s3me() with the defaults of Section 3 (u = n^0.3, cap 10,
#          lambda = 0.5 * 2 sqrt(log p / K), gamma = 10, tau_n = 0.5/(1+log u)^2)
#   EASE : causal order of Gnecco et al. (2021), used to orient the S3ME
#          candidate set (orientation-only baseline; it does not prune edges)
#   GES  : Gaussian BIC GES (pcalg) on log data; undirected CPDAG edges count
#          for the skeleton but not as directed edges
#
# Usage: Rscript exp_revision_main.R <cell-set> <reps> <cores>
#   cell-set: "main" (n = 1000, p in 50/100/200, sigma in 0/0.2)
#             "sum"  (n = 1000, p = 50, sum link)
#             "largen" (n = 5000, p = 50, sigma = 0)
#             "ba1"  (BA(1) trees: the main cells plus the sum-link and n = 5000 cells)
# Output: results/exp_revision_<cell-set>.csv (one row per replicate x method)
# ==============================================================================

suppressPackageStartupMessages({ library(parallel); library(igraph); library(pcalg); library(causalXtreme) })
root <- "/home/ubuntu/.openclaw/projects/S3ME"
source(file.path(root, "R/generators.R")); source(file.path(root, "R/s3me.R"))

args  <- commandArgs(TRUE)
set   <- if (length(args) >= 1) args[1] else "main"
reps  <- if (length(args) >= 2) as.integer(args[2]) else 50
cores <- if (length(args) >= 3) as.integer(args[3]) else 4

cells <- switch(set,
  main   = expand.grid(graph = c("ER1", "ER2", "BA2"), p = c(50, 100, 200), sigma = c(0, 0.2),
                       link = "max", n = 1000, stringsAsFactors = FALSE),
  sum    = expand.grid(graph = c("ER1", "ER2", "BA2"), p = 50, sigma = 0, link = "sum", n = 1000,
                       stringsAsFactors = FALSE),
  largen = expand.grid(graph = c("ER1", "ER2", "BA2"), p = 50, sigma = 0, link = "max", n = 5000,
                       stringsAsFactors = FALSE),
  ba1    = rbind(expand.grid(graph = "BA1", p = c(50, 100, 200), sigma = c(0, 0.2), link = "max", n = 1000,
                             stringsAsFactors = FALSE),
                 data.frame(graph = "BA1", p = 50, sigma = 0, link = "sum", n = 1000),
                 data.frame(graph = "BA1", p = 50, sigma = 0, link = "max", n = 5000)))

source(file.path(root, "R/eval_revision.R"))

one <- function(rep, cell) {
  m <- as.integer(substr(cell$graph, 3, 3)); gr <- substr(cell$graph, 1, 2)
  seed <- 10000 * match(cell$graph, c("ER1", "ER2", "BA2", "BA1")) + 100 * cell$p + rep
  d <- generate_data(n = cell$n, p = cell$p, graph = gr, edges_per_step = m, conf_targets = 0,
                     noise_sd = cell$sigma, link = cell$link, seed = seed)
  Tg <- if (cell$link == "sum") d$true_dag * 1 else minimal_dag(d$W)
  row <- function(meth, A, U, secs) {
    graphs[[meth]] <<- list(A = A * 1, U = U * 1)             # kept for SID at the final stage
    data.frame(cell, rep = rep, method = meth, t(metrics(Tg, A, U)), secs = secs)
  }
  graphs <- list()
  r <- run_s3me(d$X)
  out <- row("S3ME", r$dag, 0 * r$dag, r$time)
  out <- rbind(out, row("S3ME_screen", 0 * r$dag, r$skel_bin, NA))
  t0 <- Sys.time()
  ord <- tryCatch(ease(dat = d$X, k = floor(cell$n^0.4), both_tails = FALSE), error = function(e) NULL)
  te <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  if (!is.null(ord)) out <- rbind(out, row("EASE_on_screen", orient_by_order(r$skel_bin > 0, ord), 0 * r$dag, te))
  t0 <- Sys.time()
  g <- tryCatch(ges(new("GaussL0penObsScore", data = log(d$X))), error = function(e) NULL)
  tg <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  if (!is.null(g)) {
    M <- as(g$essgraph, "matrix") > 0                       # M[i, j]: edge i -> j present
    Dir <- M & !t(M); Und <- M & t(M)
    out <- rbind(out, row("GES", Dir * 1, Und * 1, tg))
  }
  gdir <- file.path(root, "results", "graphs", set); dir.create(gdir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(cell = cell, rep = rep, target = Tg * 1, graphs = graphs),
          file.path(gdir, sprintf("%s_p%d_s%.1f_%s_n%d_rep%02d.rds", cell$graph, cell$p, cell$sigma, cell$link, cell$n, rep)))
  out
}

set.seed(1)
dir.create(file.path(root, "results"), showWarnings = FALSE)
outfile <- file.path(root, "results", sprintf("exp_revision_%s.csv", set))
res <- NULL
for (ci in seq_len(nrow(cells))) {
  cell <- cells[ci, ]
  rr <- mclapply(seq_len(reps), one, cell = cell, mc.cores = cores, mc.preschedule = FALSE)
  bad <- vapply(rr, function(x) !is.data.frame(x), TRUE)
  if (any(bad)) message("cell ", ci, ": ", sum(bad), " replicates failed")
  res <- rbind(res, do.call(rbind, rr[!bad]))
  write.csv(res, outfile, row.names = FALSE)
  message(sprintf("[%s] cell %d/%d done (%s p=%d sigma=%.1f %s)", format(Sys.time(), "%H:%M"), ci, nrow(cells),
                  cell$graph, cell$p, cell$sigma, cell$link))
}
writeLines(capture.output(sessionInfo()), file.path(root, "results", sprintf("exp_revision_%s_sessionInfo.txt", set)))
print(aggregate(cbind(F1, prec, rec, rev, rec_core, skel_F1, shd, secs) ~ method + graph + p + sigma + link + n,
                res, function(x) round(mean(x, na.rm = TRUE), 3), na.action = na.pass))
