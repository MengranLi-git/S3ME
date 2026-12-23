#!/usr/bin/env Rscript
# Diagnostic for Supplemental Table S8: do pairs that violate Assumption 1(a) lead to errors?
# Same data as exp_revision_extra.R "assume": main_data() of Table 1 / Table S4 (n = 1000, sigma = 0).
# For each non-ancestral candidate m of node j: whether 1(a) holds, and whether S3ME selects m -> j.
suppressPackageStartupMessages({ library(parallel); library(igraph) })
root <- "/home/ubuntu/.openclaw/projects/S3ME"
source(file.path(root, "R/generators.R")); source(file.path(root, "R/s3me.R"))
source(file.path(root, "simulation/common_exact_data.R"))
args <- commandArgs(TRUE); reps <- as.integer(args[1]); cores <- as.integer(args[2])
cells <- expand.grid(graph = c("ER1", "ER2", "BA1", "BA2"), p = c(50, 100), stringsAsFactors = FALSE)
maxpath_B <- function(W) { p <- nrow(W); G <- (W > 0)
  ord <- as.integer(topo_sort(graph_from_adjacency_matrix(G * 1), mode = "out")); B <- diag(p)
  for (j in ord) for (i in which(G[, j])) B[, j] <- pmax(B[, j], B[, i] * W[i, j]); B }
one <- function(rep, cell) {
  d <- main_data(cell$graph, rep, n = 1000, sigma = 0, p = cell$p)
  r <- run_s3me(d$X); cand <- r$skel_bin > 0; A <- r$dag > 0; Tg <- minimal_dag(d$W) > 0
  B <- maxpath_B(d$W); p <- nrow(B); Am <- sweep(B, 2, colSums(B), "/"); anc <- B > 0; diag(anc) <- FALSE
  out <- list()
  for (j in seq_len(p)) {
    Nj <- which(cand[j, ]); if (!length(Nj)) next
    om <- apply(Am[, c(Nj, j), drop = FALSE], 1, max); w <- om / sum(om); An_j <- c(which(anc[, j]), j)
    for (m in Nj) if (!anc[m, j]) {
      holds <- sum(w[setdiff(c(which(anc[, m]), m), An_j)]) > 0.05
      out[[length(out) + 1]] <- c(holds = holds, selected = A[m, j], descendant = anc[j, m],
                                  node_correct = all(A[, j] == Tg[, j]))
    }
  }
  data.frame(cell, rep = rep, do.call(rbind, out))
}
res <- NULL
for (ci in seq_len(nrow(cells))) {
  rr <- mclapply(seq_len(reps), one, cell = cells[ci, , drop = FALSE], mc.cores = cores, mc.preschedule = FALSE)
  res <- rbind(res, do.call(rbind, rr[vapply(rr, is.data.frame, TRUE)]))
  write.csv(res, file.path(root, "results/diag_assume_errors.csv"), row.names = FALSE)
  message(format(Sys.time(), "%H:%M"), " cell ", ci, " done")
}
