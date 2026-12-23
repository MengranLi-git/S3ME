#!/usr/bin/env Rscript
# Upper Danube (graphicalExtremes::danube, declustered, n = 428, p = 31) with the final S3ME implementation
# and default settings, against the comparison methods of Section 5; target = 30 physical flow edges.
# Also: sensitivity to u = n^a, and nonparametric bootstrap edge frequencies (B replicates).
# Usage: Rscript app_danube.R <B> <cores>
suppressPackageStartupMessages({ library(parallel); library(igraph); library(pcalg); library(causalXtreme); library(graphicalExtremes) })
root <- "/home/ubuntu/.openclaw/projects/S3ME"
for (f in c("generators", "s3me", "baselines", "eval_revision", "scalings")) source(file.path(root, "R", paste0(f, ".R")))
args <- commandArgs(TRUE); B <- as.integer(args[1]); cores <- as.integer(args[2])
X <- as.matrix(danube$data_clustered); n <- nrow(X); p <- ncol(X)
Tg <- matrix(0, p, p); Tg[danube$flow_edges] <- 1
row <- function(meth, A, U = 0 * A) data.frame(method = meth, t(metrics(Tg, A, U)), n_edges = sum(A > 0) + sum(U[upper.tri(U)] > 0))
tm <- function(t0) as.numeric(difftime(Sys.time(), t0, units = "secs"))
out <- NULL
r <- run_s3me(X); out <- rbind(out, row("S3ME", r$dag)); cand <- r$skel_bin > 0
rp <- run_s3me(X, use_proxy = TRUE); out <- rbind(out, row("S3ME_derived_proxy", rp$dag))
ord <- ease(dat = X, k = floor(n^0.4), both_tails = FALSE); out <- rbind(out, row("EASE_on_screen", orient_by_order(cand, ord)))
g <- ges(new("GaussL0penObsScore", data = log(X))); M <- as(g$essgraph, "matrix") > 0
out <- rbind(out, row("GES", (M & !t(M)) * 1, (M & t(M)) * 1))
out <- rbind(out, row("GKL", gkl(X)))
Aq <- tryCatch(qtree(X), error = function(e) NULL); if (!is.null(Aq)) out <- rbind(out, row("QTree", Aq))
sc <- scalings_threshold(X); for (nm in names(sc$dags)) out <- rbind(out, row(paste0("Scalings_", nm), sc$dags[[nm]]))
write.csv(out, file.path(root, "results/app_danube_methods.csv"), row.names = FALSE)
saveRDS(list(S3ME = r$dag, proxy = rp$dag, skel = r$skel_bin, QTree = Aq, settings = r$settings), file.path(root, "results/app_danube_graphs.rds"))
print(out[, c("method", "F1", "prec", "rec", "rev", "skel_F1", "n_edges")], digits = 3)
# sensitivity to the tail fraction
sens <- do.call(rbind, lapply(c(0.2, 0.25, 0.3, 0.35, 0.4), function(a) {
  rr <- run_s3me(X, u = n^a); data.frame(a = a, K = rr$settings$K, t(metrics(Tg, rr$dag))) }))
write.csv(sens, file.path(root, "results/app_danube_sensitivity.csv"), row.names = FALSE); print(sens[, c("a", "K", "F1", "prec", "rec", "rev")])
# bootstrap edge frequencies (rows resampled with replacement; data are declustered)
bs <- mclapply(seq_len(B), function(b) { set.seed(900000 + b); rr <- run_s3me(X[sample.int(n, n, TRUE), ])
  list(A = rr$dag > 0, m = metrics(Tg, rr$dag)) }, mc.cores = cores)
freq <- Reduce(`+`, lapply(bs, `[[`, "A")) / B
mm <- do.call(rbind, lapply(bs, `[[`, "m"))
saveRDS(list(freq = freq, metrics = mm), file.path(root, "results/app_danube_bootstrap.rds"))
cat("bootstrap F1 mean", mean(mm[, "F1"]), "sd", sd(mm[, "F1"]), "\n")
cat("true-edge mean freq (correct dir)", mean(freq[Tg > 0]), " reversed", mean(t(freq)[Tg > 0]), "\n")
cat("estimated edges with freq >= 0.5:", sum(freq >= 0.5), "\n")
