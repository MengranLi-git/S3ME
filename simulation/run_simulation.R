# ------------------------------------------------------------------------------
# Simulation study: 50 runs
# ------------------------------------------------------------------------------
library(parallel)  # optional, for mclapply

source("R/generators.R")
source("R/skeleton.R")
source("R/orientation.R")
source("R/methods.R")
source("R/performance.R")

# ------------------------------------------------------------------------------
# Simulation study with skeleton diagnostics
# ------------------------------------------------------------------------------
n_sim <- 10   # 建议正式跑50次
n     <- 1000
p     <- 20

results <- vector("list", n_sim)

for (i in seq_len(n_sim)) {
  cat(sprintf("Run %d/%d\n", i, n_sim))
  
  tryCatch({
    # 1. Data generation
    dat <- generate_data(n = n, p = p, m = 3, seed = i,
                         conf_s = 5, graph = "ER", return_U = TRUE)
    
    # 2. Tail preprocessing — P = NULL (oracle-free)
    tail <- preprocess_tail(dat$X, q_conf = 0.90, P = dat$U)
    
    # 3. Skeleton
    skel <- run_skeleton(tail$Z, S = tail$S, deg_cap = 10, s_penalty = 0)
    
    # --- Skeleton metrics ---
    true_skel <- (dat$true_dag + t(dat$true_dag)) > 0
    pred_skel <- skel$skel_bin > 0
    skel_tp   <- sum(pred_skel &  true_skel) / 2
    skel_fp   <- sum(pred_skel & !true_skel) / 2
    skel_fn   <- sum(!pred_skel & true_skel) / 2
    
    # 4. Orientation
    res <- greedy_tail_dag(
      Z          = tail$Z,
      S          = tail$S,
      W          = NULL,
      cand       = (skel$skel_bin == 1),
      gamma      = 10,
      score_type = "bic",
      indeg_cap  = Inf,
      verbose    = FALSE
    )
    
    # --- Final DAG metrics ---
    tp  <- sum(res$adj == 1 & dat$true_dag == 1)
    fp  <- sum(res$adj == 1 & dat$true_dag == 0)
    fn  <- sum(res$adj == 0 & dat$true_dag == 1)
    shd <- sum(res$adj != dat$true_dag)
    
    results[[i]] <- data.frame(
      run            = i,
      n_true         = sum(dat$true_dag),
      # skeleton
      skel_tp        = skel_tp,
      skel_fp        = skel_fp,
      skel_fn        = skel_fn,
      skel_precision = ifelse(skel_tp + skel_fp > 0, skel_tp / (skel_tp + skel_fp), NA),
      skel_recall    = ifelse(skel_tp + skel_fn > 0, skel_tp / (skel_tp + skel_fn), NA),
      # final dag
      tp        = tp,
      fp        = fp,
      fn        = fn,
      shd       = shd,
      precision = ifelse(tp + fp > 0, tp / (tp + fp), NA),
      recall    = ifelse(tp + fn > 0, tp / (tp + fn), NA),
      f1        = 2 * tp / (2 * tp + fp + fn)
    )
    
  }, error = function(e) {
    cat(sprintf("  ERROR in run %d: %s\n", i, e$message))
    results[[i]] <<- NULL
  })
}

# ------------------------------------------------------------------------------
# Summarise
# ------------------------------------------------------------------------------
df <- do.call(rbind, Filter(Negate(is.null), results))
cat("\n===== Summary across", nrow(df), "runs =====\n")

cat("\n--- Skeleton ---\n")
skel_cols <- c("skel_tp","skel_fp","skel_fn","skel_precision","skel_recall")
print(round(t(sapply(df[, skel_cols], function(x) c(mean=mean(x,na.rm=T), sd=sd(x,na.rm=T)))), 3))

cat("\n--- Final DAG ---\n")
dag_cols <- c("shd","precision","recall","f1","tp","fp","fn")
print(round(t(sapply(df[, dag_cols], function(x) c(mean=mean(x,na.rm=T), sd=sd(x,na.rm=T)))), 3))

# ------------------------------------------------------------------------------
# Sanity check: FN来源
# ------------------------------------------------------------------------------
cat("\n--- FN attribution (skeleton vs orientation) ---\n")
cat(sprintf("  Skeleton FN (mean): %.2f  — edges never in candidate set\n",   mean(df$skel_fn)))
cat(sprintf("  Orientation FN (mean): %.2f  — edges in skeleton but lost/flipped\n",
            mean(df$fn - df$skel_fn)))