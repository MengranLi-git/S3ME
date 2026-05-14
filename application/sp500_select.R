# ==============================================================================
# Lambda selection via BIC curve
# NOTE: Run after sp500.R (requires Z, S, p, k in environment)
# ==============================================================================

lambda_base <- sqrt(log(p + 1) / k)
lambda_mults <- c(2, 5, 10, 15, 20, 30)
lambda_grid  <- lambda_base * lambda_mults

results <- data.frame(
  lambda_mult  = lambda_mults,
  lambda_val   = round(lambda_grid, 4),
  skel_edges   = NA_integer_,
  dag_edges    = NA_integer_,
  bic          = NA_real_
)

cat("Running BIC curve over lambda multipliers:", lambda_mults, "\n\n")

for (i in seq_along(lambda_grid)) {
  cat(sprintf("[%d/%d] lambda x%d ...", i, length(lambda_grid), lambda_mults[i]))
  
  skel_tmp <- run_skeleton(Z, S,
                           deg_cap   = 10,
                           lambda    = lambda_grid[i],
                           s_penalty = 0,
                           rule      = "OR")
  
  res_tmp <- greedy_tail_dag(Z, S = S, W = NULL,
                             cand       = (skel_tmp$skel_bin == 1),
                             score_type = "bic",
                             gamma      = 10,
                             indeg_cap  = 10,
                             verbose    = FALSE)
  
  results$skel_edges[i] <- as.integer(sum(skel_tmp$skel_bin) / 2)
  results$dag_edges[i]  <- as.integer(sum(res_tmp$adj))
  results$bic[i]        <- round(res_tmp$total_score, 2)
  
  cat(sprintf(" skel=%d  dag=%d  BIC=%.2f\n",
              results$skel_edges[i], results$dag_edges[i], results$bic[i]))
}

cat("\n=== BIC Curve Results ===\n")
print(results)
cat("\nBest lambda multiplier (min BIC):", results$lambda_mult[which.min(results$bic)], "\n")

# Plot
pdf("application/results/app2_select_bic_curve.pdf", width = 10, height = 5)
par(mfrow = c(1, 2))

plot(results$lambda_mult, results$bic,
     type = "b", pch = 19, col = "steelblue",
     xlab = "Lambda multiplier (c)", ylab = "Total BIC score",
     main = "BIC vs Lambda")
abline(v = results$lambda_mult[which.min(results$bic)],
       lty = 2, col = "red")

plot(results$lambda_mult, results$dag_edges,
     type = "b", pch = 19, col = "darkorange",
     xlab = "Lambda multiplier (c)", ylab = "DAG edges",
     main = "DAG sparsity vs Lambda")
abline(v = results$lambda_mult[which.min(results$bic)],
       lty = 2, col = "red")

par(mfrow = c(1, 1))
dev.off()
cat("BIC curve saved to application/results/app2_select_bic_curve.pdf\n")