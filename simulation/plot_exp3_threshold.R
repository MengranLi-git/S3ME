#!/usr/bin/env Rscript
# ==============================================================================
# Plot Experiment 3: Threshold Sensitivity
# Generates: reports/exp3_threshold_sensitivity.pdf
# ==============================================================================


rds_path <- "simulation/output/exp3_threshold.rds"
out_pdf   <- "application/results/exp3_threshold_sensitivity.pdf"

results <- readRDS(rds_path)

# ── helper: safe scalar extractor ─────────────────────────────────────────────
get_scalar <- function(x, ...) {
  v <- x
  for (key in list(...)) v <- v[[key]]
  if (is.null(v) || length(v) == 0) NA_real_ else v
}

# ── extract beta values from keys, map to new parameterisation ────────────────
# Old: q = 1 - n^{-beta_old}  =>  New: q = 1 - n^{beta_new}/n
# Same threshold when beta_new = 1 - beta_old
keys          <- names(results)
beta_vals_old <- as.numeric(sub("beta", "", keys))
ord           <- order(beta_vals_old)
keys          <- keys[ord]
beta_vals     <- 1 - beta_vals_old[ord]   # mapped to new parameterisation

# ── compute means ─────────────────────────────────────────────────────────────
skel_f1  <- sapply(keys, function(k)
  mean(sapply(results[[k]], function(x) get_scalar(x, "S3ME_skeleton", "skeleton", "F1")),  na.rm=TRUE))
dag_f1   <- sapply(keys, function(k)
  mean(sapply(results[[k]], function(x) get_scalar(x, "S3ME", "directed", "F1")),  na.rm=TRUE))
skel_shd <- sapply(keys, function(k)
  mean(sapply(results[[k]], function(x) get_scalar(x, "S3ME_skeleton", "skeleton", "SHD")), na.rm=TRUE))
dag_shd  <- sapply(keys, function(k)
  mean(sapply(results[[k]], function(x) get_scalar(x, "S3ME", "directed", "SHD")),  na.rm=TRUE))

# ── colours ───────────────────────────────────────────────────────────────────
col_skel <- "#3D7DC8"   # blue
col_dag  <- "#C0392B"   # red

# ── plot function ──────────────────────────────────────────────────────────────
make_plots <- function() {
  # Two panels side by side; leave a small bottom margin for the shared legend
  layout(matrix(1:2, nrow=1), widths=c(1, 1))

  # ── shared margin: top/right/bottom(plot)/left
  par(mar = c(4.5, 4.5, 3, 1.5), oma = c(3.5, 0, 0, 0))

  # ── Panel 1: F1 ────────────────────────────────────────────────────────────
  y_min <- min(skel_f1, dag_f1, na.rm=TRUE)
  y_max <- max(skel_f1, dag_f1, na.rm=TRUE)
  y_pad <- (y_max - y_min) * 0.12
  plot(beta_vals, skel_f1,
       type = "b", pch = 21, bg = col_skel, col = col_skel, lwd = 1.8, cex = 1.2,
       ylim = c(y_min - y_pad, y_max + y_pad),
       xlab = expression(beta), ylab = "F1",
       main = expression("F1 vs threshold (" * 1 - n^beta / n * ")"),
       cex.main = 1.1, cex.axis = 1.0, cex.lab = 1.1)
  lines(beta_vals, dag_f1,
        type = "b", pch = 24, bg = col_dag, col = col_dag, lwd = 1.8, cex = 1.2)

  # ── Panel 2: SHD ───────────────────────────────────────────────────────────
  y_min <- min(skel_shd, dag_shd, na.rm=TRUE)
  y_max <- max(skel_shd, dag_shd, na.rm=TRUE)
  y_pad <- (y_max - y_min) * 0.12
  plot(beta_vals, skel_shd,
       type = "b", pch = 21, bg = col_skel, col = col_skel, lwd = 1.8, cex = 1.2,
       ylim = c(y_min - y_pad, y_max + y_pad),
       xlab = expression(beta), ylab = "SHD",
       main = expression("SHD vs threshold (" * 1 - n^beta / n * ")"),
       cex.main = 1.1, cex.axis = 1.0, cex.lab = 1.1)
  lines(beta_vals, dag_shd,
        type = "b", pch = 24, bg = col_dag, col = col_dag, lwd = 1.8, cex = 1.2)

  # ── Two legends in outer bottom margin (left = F1, right = SHD) ───────────
  par(fig = c(0, 0.5, 0, 1), oma = c(0,0,0,0), mar = c(0,0,0,0), new = TRUE)
  plot.new()
  legend("bottom",
         legend    = c("Skeleton F1", "DAG F1"),
         col       = c(col_skel, col_dag),
         pt.bg     = c(col_skel, col_dag),
         pch       = c(21, 24),
         lwd       = 1.8, pt.cex = 1.2,
         horiz     = TRUE, bty = "n",
         x.intersp = 0.6,
         inset     = c(0, 0.03),
         cex       = 1.0)

  par(fig = c(0.5, 1, 0, 1), oma = c(0,0,0,0), mar = c(0,0,0,0), new = TRUE)
  plot.new()
  legend("bottom",
         legend    = c("Skeleton SHD", "DAG SHD"),
         col       = c(col_skel, col_dag),
         pt.bg     = c(col_skel, col_dag),
         pch       = c(21, 24),
         lwd       = 1.8, pt.cex = 1.2,
         horiz     = TRUE, bty = "n",
         x.intersp = 0.6,
         inset     = c(0, 0.03),
         cex       = 1.0)
}

# ── Save PDF ──────────────────────────────────────────────────────────────────
pdf(out_pdf, width = 9, height = 4.5)
make_plots()
dev.off()
cat("Saved:", out_pdf, "\n")
