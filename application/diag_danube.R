# Danube direction diagnostics: (1) S3ME stage 2 on the physical flow skeleton; (2) score change from
# reversing each misoriented edge of the default fit; (3) bootstrap frequency of each direction.
suppressPackageStartupMessages(library(graphicalExtremes))
root <- "/home/ubuntu/.openclaw/projects/S3ME"
for (f in c("generators", "s3me", "baselines", "eval_revision")) source(file.path(root, "R", paste0(f, ".R")))
X <- as.matrix(danube$data_clustered); p <- ncol(X)
Tg <- matrix(0, p, p); Tg[danube$flow_edges] <- 1
r <- run_s3me(X); A <- r$dag > 0; st <- r$settings
tt <- tail_transform(X, st$u); Zc <- tt$Zc
skel <- (Tg + t(Tg)) > 0
fx <- greedy_path_dag_fast(Zc, skel, st$tau, st$gamma, st$q0)$adj
fx_nopen <- greedy_path_dag_fast(Zc, skel, st$tau, 0, st$q0)$adj         # no EBIC edge penalty
cat("default:\n"); print(round(metrics(Tg, A * 1), 3))
cat("fixed flow skeleton:\n"); print(round(metrics(Tg, fx * 1), 3))
cat("fixed flow skeleton, gamma = 0:\n"); print(round(metrics(Tg, fx_nopen * 1), 3))
# orientation of the 30 flow edges when all are forced in: compare node scores of the two directions given the rest
cand <- r$skel_bin > 0; s0 <- score_graph(Zc, cand, A * 1, st$tau, st$gamma, st$q0)
b <- readRDS(file.path(root, "results/app_danube_bootstrap.rds"))$freq
rev <- which(A & t(Tg > 0), arr.ind = TRUE)                                # estimated i -> j, flow is j -> i
cat("\nmisoriented edges (estimated i->j; flow j->i): score change if reversed (>0 = flow direction scores worse)\n")
for (k in seq_len(nrow(rev))) { i <- rev[k, 1]; j <- rev[k, 2]; B <- A * 1; B[i, j] <- 0; B[j, i] <- 1
  cyc <- any(diag(.closure(B)) > 0)
  d <- if (cyc) NA else score_graph(Zc, cand, B, st$tau, st$gamma, st$q0) - s0
  cat(sprintf("%2d->%2d  dScore %8.3f  rel %6.4f  boot est-dir %.2f  flow-dir %.2f%s\n", i, j, d, d / abs(s0), b[i, j], b[j, i], if (cyc) "  (reversal creates cycle)" else "")) }
cor_ok <- which(A & Tg > 0, arr.ind = TRUE)
cat("\ncorrectly oriented edges: median boot freq est-dir", median(b[cor_ok]), " opposite", median(t(b)[cor_ok]), "\n")
