#!/usr/bin/env Rscript
# Which true edges does S3ME miss on in-hub BA(1) trees? Same data and seeds as the BA(1), p = 50, sigma = 0.2
# cell of exp_revision_main.R (set "ba1"). For every target edge: in-degree of its head, whether it survived
# screening, whether S3ME recovered it. Usage: Rscript check_inhub_missed.R <reps> <cores>
suppressPackageStartupMessages({ library(parallel); library(igraph) })
root <- "/home/ubuntu/.openclaw/projects/S3ME"
source(file.path(root, "R/generators.R")); source(file.path(root, "R/s3me.R"))
args <- commandArgs(TRUE); reps <- as.integer(args[1]); cores <- as.integer(args[2])
one <- function(rep) {
  p <- 50; seed <- 10000 * 4 + 100 * p + rep
  d <- generate_data(n = 1000, p = p, graph = "BA", edges_per_step = 1, conf_targets = 0, noise_sd = 0.2,
                     link = "max", seed = seed)
  Tg <- minimal_dag(d$W) > 0; r <- run_s3me(d$X); A <- r$dag > 0; S <- r$skel_bin > 0
  e <- which(Tg, arr.ind = TRUE)
  data.frame(rep = rep, from = e[, 1], to = e[, 2], indeg = colSums(Tg)[e[, 2]],
             screened = S[e] | t(S)[e], recovered = A[e], reversed = t(A)[e])
}
res <- do.call(rbind, mclapply(seq_len(reps), one, mc.cores = cores))
write.csv(res, file.path(root, "results/check_inhub_missed.csv"), row.names = FALSE)
res$deg <- cut(res$indeg, c(0, 1, 2, 4, 8, Inf), labels = c("1", "2", "3-4", "5-8", ">8"))
print(aggregate(cbind(n = 1, screened, recovered, reversed) ~ deg, res, function(x) if (all(x == 1)) sum(x) else round(mean(x), 3)))
cat("overall recall", round(mean(res$recovered), 3), "\n")
