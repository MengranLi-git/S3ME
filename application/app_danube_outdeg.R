#!/usr/bin/env Rscript
# Upper Danube: S3ME with and without the river-network constraint outdeg_cap = 1 (every gauge has
# at most one downstream neighbour, the structural prior built into QTree), over u = n^a and q.
# Both stages are rerun for each setting. Output: results/app_danube_outdeg.csv
suppressPackageStartupMessages(library(graphicalExtremes))
root <- "/home/ubuntu/.openclaw/projects/S3ME"
for (f in c("s3me", "baselines", "eval_revision")) source(file.path(root, "R", paste0(f, ".R")))
X <- as.matrix(danube$data_clustered); n <- nrow(X); p <- ncol(X)
Tg <- matrix(0, p, p); Tg[danube$flow_edges] <- 1
row <- function(meth, a, q, A) { m <- metrics(Tg, A)
  data.frame(method = meth, a = a, q = q, edges = sum(A), dirF1 = m[["F1"]], skelF1 = m[["skel_F1"]],
             reversed = sum(A * t(Tg)), extra = sum(A * (1 - Tg) * (1 - t(Tg))), max_children = max(rowSums(A)),
             up_6_7 = A[6, 7], up_14_15 = A[14, 15]) }
out <- row("QTree", NA, NA, qtree(X))
for (a in c(.25, .3, .35)) for (q in c(.025, .05)) for (cap in c(Inf, 1))
  out <- rbind(out, row(if (is.finite(cap)) "S3ME_outdeg1" else "S3ME", a, q,
                        run_s3me(X, u = n^a, q0 = q, outdeg_cap = cap)$dag))
print(out, digits = 3, row.names = FALSE)
write.csv(out, file.path(root, "results/app_danube_outdeg.csv"), row.names = FALSE)
