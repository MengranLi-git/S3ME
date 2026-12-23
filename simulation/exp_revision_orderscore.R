#!/usr/bin/env Rscript
# ==============================================================================
# Control experiment (2026-10-28): does the tail-risk score add edge selection beyond a causal order?
# On the same data and the same S3ME candidate set, compare
#   S3ME            : full method
#   EASE_on_screen  : EASE order applied to the candidate set, no edge selection
#   EASE_order_score: tail-risk score and greedy search restricted to parents preceding the node
#                     in the EASE order (run_s3me_order, R/order_score.R)
#   True_order_score: same, with the true causal order (oracle reference)
# Graphs ER(2) and in-hub BA(1), p in {50, 100, 200}, n = 1000, sigma = 0.2.
# Usage: Rscript exp_revision_orderscore.R <reps> <cores>
# ==============================================================================
suppressPackageStartupMessages({ library(parallel); library(igraph); library(causalXtreme) })
root <- "/home/ubuntu/.openclaw/projects/S3ME"
source(file.path(root, "R/generators.R")); source(file.path(root, "R/s3me.R"))
source(file.path(root, "R/order_score.R")); source(file.path(root, "R/eval_revision.R"))
source(file.path(root, "simulation/common_exact_data.R"))   # data of Table 1 (2026-11-13)
args <- commandArgs(TRUE)
reps  <- if (length(args) >= 1) as.integer(args[1]) else 50
cores <- if (length(args) >= 2) as.integer(args[2]) else 4

cells <- expand.grid(graph = c("ER2", "BA1"), p = c(50, 100, 200), stringsAsFactors = FALSE)
cells$sigma <- 0.2; cells$n <- 1000

one <- function(rep, cell) {
  d <- main_data(cell$graph, rep, n = cell$n, sigma = cell$sigma, p = cell$p); Tg <- target_of(d)
  row <- function(meth, A, secs) data.frame(cell, rep = rep, method = meth, t(metrics(Tg, A, 0 * A)), secs = secs)
  r <- run_s3me(d$X); cand <- r$skel_bin > 0
  out <- row("S3ME", r$dag, r$time)
  t0 <- Sys.time()
  ord <- tryCatch(ease(dat = d$X, k = floor(cell$n^0.4), both_tails = FALSE), error = function(e) NULL)
  te <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  if (!is.null(ord)) {
    out <- rbind(out, row("EASE_on_screen", orient_by_order(cand, ord), te))
    o <- run_s3me_order(d$X, ord, cand = cand)
    out <- rbind(out, row("EASE_order_score", o$dag, te + o$time))
  }
  tord <- as.integer(topo_sort(graph_from_adjacency_matrix(d$true_dag)))
  o2 <- run_s3me_order(d$X, tord, cand = cand)
  out <- rbind(out, row("True_order_score", o2$dag, o2$time))
  out
}

outfile <- file.path(root, "results", "exp_revision_orderscore.csv"); res <- NULL
for (ci in seq_len(nrow(cells))) {
  cell <- cells[ci, ]
  rr <- mclapply(seq_len(reps), one, cell = cell, mc.cores = cores, mc.preschedule = FALSE)
  bad <- vapply(rr, function(x) !is.data.frame(x), TRUE)
  if (any(bad)) message("cell ", ci, ": ", sum(bad), " replicates failed: ", conditionMessage(attr(rr[[which(bad)[1]]], "condition")))
  res <- rbind(res, do.call(rbind, rr[!bad])); write.csv(res, outfile, row.names = FALSE)
  message(sprintf("[%s] orderscore cell %d/%d done (%s p=%d)", format(Sys.time(), "%H:%M"), ci, nrow(cells), cell$graph, cell$p))
}
writeLines(capture.output(sessionInfo()), file.path(root, "results", "exp_revision_orderscore_sessionInfo.txt"))
