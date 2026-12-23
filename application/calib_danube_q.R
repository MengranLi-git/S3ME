# Calibration for the choice of q0 (and a) at the Danube sample size, without using the river network:
# same simulated designs as calib_danube.R (n = 428, p = 31, with and without a basin-wide shock), paired seeds.
library(parallel)
root <- "/home/ubuntu/.openclaw/projects/S3ME"; for (f in c("s3me","eval_revision","generators","baselines")) source(file.path(root,"R",paste0(f,".R")))
set <- expand.grid(a = c(0.25, 0.3), q0 = c(0.025, 0.05))
res <- NULL
for (shock in 0:1) {
  rr <- mclapply(1:50, function(r) { d <- generate_data(n = 428, p = 31, graph = "BA", edges_per_step = 1, n_latent = 3,
      conf_targets = if (shock) 31 else 0, noise_sd = 0.2, seed = 940000 + 1000 * shock + r, conf_type = "maxlin")
    Tg <- minimal_dag(d$W)
    sapply(seq_len(nrow(set)), function(k) metrics(Tg, run_s3me(d$X, u = 428^set$a[k], q0 = set$q0[k])$dag)["F1"]) }, mc.cores = 4)
  M <- do.call(rbind, rr)
  res <- rbind(res, data.frame(shock = shock, set, F1 = colMeans(M), se = apply(M, 2, sd) / sqrt(nrow(M)),
                               win_vs_default = colMeans(M > M[, which(set$a == 0.3 & set$q0 == 0.05)]))) }
write.csv(res, file.path(root, "results/app_danube_calibration_q.csv"), row.names = FALSE); print(res, digits = 3)
