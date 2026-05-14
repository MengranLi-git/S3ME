# Danube real-data run: evaluation + true/estimated DAG comparison

suppressPackageStartupMessages({
  library(glmnet)
  library(igraph)
})

# ---- package/data loading ----
if (!exists("danube")) {
  if (requireNamespace("extremal", quietly = TRUE)) {
    suppressPackageStartupMessages(library(extremal))
    if (!exists("danube")) {
      try(data("danube", package = "extremal"), silent = TRUE)
    }
  }
}
if (!exists("danube")) {
  if (requireNamespace("graphicalExtremes", quietly = TRUE)) {
    suppressPackageStartupMessages(library(graphicalExtremes))
    if (!exists("danube")) {
      data("danube", package = "graphicalExtremes")
    }
  }
}
if (!exists("danube")) {
  stop("Cannot find danube dataset (checked extremal and graphicalExtremes).")
}


source("R/skeleton.R")
source("R/orientation.R")

# fallback in case orientation.R header is ahead of implementation
if (!exists("make_tail_weights")) {
  make_tail_weights <- function(Z, mode = "Zpos", k = NULL) {
    if (mode == "Zpos") return((Z > 0) * 1)
    matrix(1, nrow(Z), ncol(Z))
  }
}

# ---- data ----
X <- danube$data_clustered
if (is.null(colnames(X))) colnames(X) <- paste0("V", seq_len(ncol(X)))
n <- nrow(X)
p <- ncol(X)
cat("n =", n, ", p =", p, "\n")

# ---- hyperparameters (same as application1.R) ----
q_conf <- 0.9
deg_cap <- 10
indeg_cap <- 10
gamma <- 5.0

# ---- preprocessing + skeleton + orientation ----
tail_out <- preprocess_tail(X, q_conf = q_conf)
Z <- tail_out$Z
S <- tail_out$S
cat("Tail sample size k_exc =", nrow(Z), "\n")

skel_out <- run_skeleton(
  Z, S,
  deg_cap = deg_cap,
  lambda = NULL,
  s_penalty = 0,
  rule = "OR"
)
skel_bin <- skel_out$skel_bin

res <- greedy_tail_dag(
  Z, S = S, W = NULL,
  cand = (skel_bin == 1),
  score_type = "bic",
  gamma = gamma,
  indeg_cap = indeg_cap,
  verbose = TRUE
)
A_hat <- res$adj * 1L

# ---- true DAG ----
A_true <- matrix(0L, p, p)
edges <- rbind(
  c(12,11), c(11,10), c(10,9), c(9,8), c(8,7), c(7,6),
  c(6,5),   c(5,4),   c(4,3),  c(3,2), c(2,1),
  c(22,21), c(21,20), c(20,7),
  c(19,18), c(18,17), c(17,16), c(16,15), c(15,14), c(14,2),
  c(29,28), c(28,31), c(31,30), c(30,13), c(13,1),
  c(27,26), c(26,25), c(25,4),
  c(24,23), c(23,4)
)
for (i in seq_len(nrow(edges))) A_true[edges[i, 1], edges[i, 2]] <- 1L

# ---- metrics (same definitions as application1.R) ----
A_hat_bin <- (A_hat > 0) * 1L
skel_true <- (A_true + t(A_true) > 0) * 1L
skel_hat <- (A_hat_bin + t(A_hat_bin) > 0) * 1L

ut <- upper.tri(skel_true)
TP_skel <- sum(skel_hat[ut] == 1 & skel_true[ut] == 1)
FP_skel <- sum(skel_hat[ut] == 1 & skel_true[ut] == 0)
FN_skel <- sum(skel_hat[ut] == 0 & skel_true[ut] == 1)

precision_skel <- if ((TP_skel + FP_skel) == 0) NA_real_ else TP_skel / (TP_skel + FP_skel)
recall_skel <- if ((TP_skel + FN_skel) == 0) NA_real_ else TP_skel / (TP_skel + FN_skel)
F1_skel <- if (is.na(precision_skel) || is.na(recall_skel) || (precision_skel + recall_skel) == 0) {
  NA_real_
} else {
  2 * precision_skel * recall_skel / (precision_skel + recall_skel)
}

correct_dir <- sum(A_hat_bin == 1 & A_true == 1)
flipped_dir <- sum(A_hat_bin == 1 & t(A_true) == 1)
unoriented <- TP_skel - correct_dir - flipped_dir

correct_rate <- if (TP_skel == 0) NA_real_ else correct_dir / TP_skel
flipped_rate <- if (TP_skel == 0) NA_real_ else flipped_dir / TP_skel

cat("=== Skeleton (undirected) ===\n")
cat("TP:", TP_skel, " FP:", FP_skel, " FN:", FN_skel, "\n")
cat("Precision:", round(precision_skel, 3), "\n")
cat("Recall:", round(recall_skel, 3), "\n")
cat("F1:", round(F1_skel, 3), "\n")

cat("\n=== Orientation (among skeleton TP) ===\n")
cat("Correct direction:", correct_dir, "/", TP_skel, "=", round(correct_rate, 3), "\n")
cat("Flipped direction:", flipped_dir, "/", TP_skel, "=", round(flipped_rate, 3), "\n")
cat("Unoriented:", unoriented, "/", TP_skel, "\n")

# ---- plotting ----
out_dir <- "application/results"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

g <- graph_from_adjacency_matrix(A_hat_bin, mode = "directed", diag = FALSE)
g_true <- graph_from_adjacency_matrix(A_true, mode = "directed", diag = FALSE)
V(g)$name <- colnames(X)
V(g_true)$name <- colnames(X)

# Coordinate source: graphicalExtremes::danube$info$Long / $Lat
if (is.null(danube$info) || !all(c("Long", "Lat") %in% colnames(danube$info))) {
  stop("danube$info with Long/Lat columns is required for geographic layout.")
}
if (nrow(danube$info) != p) {
  stop("Row count mismatch: danube$info does not match number of nodes.")
}

lon <- as.numeric(danube$info$Long)
lat <- as.numeric(danube$info$Lat)

# Equirectangular projection (longitude adjusted by mean latitude)
x_geo <- lon * cos(mean(lat) * pi / 180)
y_geo <- lat
xy <- cbind(x_geo, y_geo)
xy <- scale(xy, center = TRUE, scale = FALSE)

# Rotate so main stem (12 -> 1) runs roughly left-to-right
up_idx <- 12L
down_idx <- 1L
dv <- xy[down_idx, ] - xy[up_idx, ]
theta <- atan2(dv[2], dv[1])
layout_mat <- cbind(
  xy[, 1] * cos(-theta) - xy[, 2] * sin(-theta),
  xy[, 1] * sin(-theta) + xy[, 2] * cos(-theta)
)

# Ensure downstream direction is left-to-right
if (layout_mat[down_idx, 1] < layout_mat[up_idx, 1]) {
  layout_mat[, 1] <- -layout_mat[, 1]
}

# Slightly stretch vertical axis, then apply anchor-preserving repulsion
# to reduce local node overlap while keeping basin geometry.
layout_mat[, 2] <- 1.12 * layout_mat[, 2]

spread_layout <- function(layout0, min_dist, anchor_w = 0.10, step = 0.35, iters = 250) {
  L <- layout0
  n <- nrow(L)
  set.seed(42)
  for (it in seq_len(iters)) {
    disp <- matrix(0, n, 2)
    for (i in 1:(n - 1)) {
      for (j in (i + 1):n) {
        dvec <- L[i, ] - L[j, ]
        d <- sqrt(sum(dvec^2))
        if (d < min_dist) {
          if (d < 1e-8) {
            dvec <- c(runif(1, -1, 1), runif(1, -1, 1))
            d <- sqrt(sum(dvec^2))
          }
          push <- ((min_dist - d) / 2) * (dvec / d)
          disp[i, ] <- disp[i, ] + push
          disp[j, ] <- disp[j, ] - push
        }
      }
    }
    L <- L + step * disp + anchor_w * (layout0 - L)
  }
  L
}

diag_len <- sqrt(diff(range(layout_mat[, 1]))^2 + diff(range(layout_mat[, 2]))^2)
min_dist <- 0.045 * diag_len
layout_mat <- spread_layout(layout_mat, min_dist = min_dist)

layout_mat <- scale(layout_mat, center = TRUE, scale = FALSE)
layout_mat <- as.matrix(layout_mat)
rownames(layout_mat) <- colnames(X)
colnames(layout_mat) <- c("x", "y")

# Basin-based node colors (matching Danube tributary groups)
basin_group <- rep("main", p)
basin_group[c(11, 12, 15, 16, 17, 18, 19, 20, 21, 22, 28, 29, 30, 31)] <- "alpine"
basin_group[c(23, 24, 25, 26, 27)] <- "north"
basin_group[14] <- "confluence"

basin_palette <- c(
  main = "#0F9FB3",       # Danube main stem
  alpine = "#E56B6F",     # Alpine tributaries
  north = "#E9E64A",      # Northern tributaries
  confluence = "#34D3EB"  # Confluence station
)
node_fill <- unname(basin_palette[basin_group])

coords_path <- file.path(out_dir, "danube_node_coordinates.csv")
coords_df <- data.frame(
  node = colnames(X),
  long = lon,
  lat = lat,
  x_layout = layout_mat[, 1],
  y_layout = layout_mat[, 2]
)
write.csv(coords_df, coords_path, row.names = FALSE)

# true physical flow
true_path <- file.path(out_dir, "danube_true_flow.pdf")
pdf(true_path, width = 7.0, height = 5.8)
plot(g_true,
     layout = layout_mat,
     vertex.size = 10,
     vertex.label.cex = 0.62,
     vertex.label.color = "#1F2937",
     vertex.color = node_fill,
     edge.color = "#1F2937",
     edge.arrow.size = 0.35,
     edge.width = 1.2,
     main = "True Physical Flow DAG (Geographic Layout)")
dev.off()

# estimated extremal DAG
est_path <- file.path(out_dir, "danube_estimated_dag.pdf")
pdf(est_path, width = 7.0, height = 5.8)
plot(g,
     layout = layout_mat,
     vertex.size = 10,
     vertex.label.cex = 0.62,
     vertex.label.color = "#1F2937",
     vertex.color = node_fill,
     edge.color = "#1F2937",
     edge.arrow.size = 0.35,
     edge.width = 1.2,
     main = "Estimated Extremal DAG (Geographic Layout)")
dev.off()

# side-by-side compare (same fixed layout on both panels)
compare_path <- file.path(out_dir, "danube_compare.pdf")
pdf(compare_path, width = 14, height = 5.8)
op <- par(mfrow = c(1, 2), mar = c(1, 1, 3, 1))
plot(g_true,
     layout = layout_mat,
     vertex.size = 9,
     vertex.label.cex = 0.56,
     vertex.label.color = "#1F2937",
     vertex.color = node_fill,
     edge.color = "#1F2937",
     edge.arrow.size = 0.30,
     edge.width = 1.1,
     main = "True Physical Flow")
plot(g,
     layout = layout_mat,
     vertex.size = 9,
     vertex.label.cex = 0.56,
     vertex.label.color = "#1F2937",
     vertex.color = node_fill,
     edge.color = "#1F2937",
     edge.arrow.size = 0.30,
     edge.width = 1.1,
     main = "Estimated Extremal DAG")
legend("bottomleft", bty = "n", cex = 0.76,
       legend = c("Danube main stem", "Alpine tributaries", "Northern tributaries", "Confluence station"),
       pt.bg = c(basin_palette["main"], basin_palette["alpine"], basin_palette["north"], basin_palette["confluence"]),
       pch = 21, pt.cex = 1.4, col = "#111827")
par(op)
dev.off()

# one-panel error overlay: correct / flipped / false / missing
overlay_path <- file.path(out_dir, "danube_overlay_error_types.pdf")

# edge sets
est_edges <- which(A_hat_bin == 1, arr.ind = TRUE)
true_edges <- which(A_true == 1, arr.ind = TRUE)

correct_edges <- est_edges[A_true[est_edges] == 1, , drop = FALSE]
flipped_edges <- est_edges[A_true[cbind(est_edges[, 2], est_edges[, 1])] == 1, , drop = FALSE]
false_edges <- est_edges[(A_true[est_edges] == 0) &
                           (A_true[cbind(est_edges[, 2], est_edges[, 1])] == 0), , drop = FALSE]

missing_idx <- which(A_true == 1 & A_hat_bin == 0 & t(A_hat_bin) == 0, arr.ind = TRUE)
missing_edges <- missing_idx

draw_edge_set <- function(edge_mat, layout, col, lwd = 1.5, lty = 1, arr = 0.18) {
  if (is.null(edge_mat) || nrow(edge_mat) == 0) return(invisible(NULL))
  for (k in seq_len(nrow(edge_mat))) {
    i <- edge_mat[k, 1]
    j <- edge_mat[k, 2]
    xi <- layout[i, 1]; yi <- layout[i, 2]
    xj <- layout[j, 1]; yj <- layout[j, 2]
    dx <- xj - xi; dy <- yj - yi
    d <- sqrt(dx^2 + dy^2)
    if (d < 1e-8) next
    # trim arrows so heads/tails do not sit on node centers
    trim <- 0.009 * sqrt(diff(range(layout[,1]))^2 + diff(range(layout[,2]))^2)
    x0 <- xi + trim * dx / d
    y0 <- yi + trim * dy / d
    x1 <- xj - trim * dx / d
    y1 <- yj - trim * dy / d
    arrows(x0, y0, x1, y1, length = arr, angle = 14, code = 2,
           col = col, lwd = lwd, lty = lty, lend = "round", ljoin = "round")
  }
}

pdf(overlay_path, width = 8.4, height = 6.0)
par(mar = c(1.6, 1.2, 2.2, 1.2))

xr <- range(layout_mat[, 1]); yr <- range(layout_mat[, 2])
dx <- diff(xr); dy <- diff(yr)
plot(layout_mat,
     type = "n",
     xlab = "", ylab = "", axes = FALSE,
     xlim = c(xr[1] - 0.06 * dx, xr[2] + 0.48 * dx),
     ylim = c(yr[1] - 0.10 * dy, yr[2] + 0.10 * dy),
     main = "Danube: edge-type overlay")

# draw in back-to-front order
# missing true edges (light dashed gray)
if (nrow(missing_edges) > 0) draw_edge_set(missing_edges, layout_mat,
                                            col = adjustcolor("#6B7280", alpha.f = 0.70),
                                            lwd = 1.2, lty = 3, arr = 0.055)
# correct estimated edges (de-emphasized light blue)
if (nrow(correct_edges) > 0) draw_edge_set(correct_edges, layout_mat,
                                           col = "#1D4ED8",
                                           lwd = 2.35, lty = 1, arr = 0.070)
# false estimated edges (highlighted red)
if (nrow(false_edges) > 0) draw_edge_set(false_edges, layout_mat,
                                         col = "#DC2626", lwd = 1.65, lty = 1, arr = 0.075)
# flipped estimated edges (highlighted orange)
if (nrow(flipped_edges) > 0) draw_edge_set(flipped_edges, layout_mat,
                                           col = "#B45309", lwd = 1.75, lty = 1, arr = 0.080)

# nodes + station numbers inside circles
points(layout_mat[, 1], layout_mat[, 2], pch = 21, bg = "#FFFFFF", col = "#111827", cex = 2.28, lwd = 1.35)
labels_num <- gsub("^X", "", colnames(X))
text(layout_mat[, 1], layout_mat[, 2], labels = labels_num,
     cex = 0.72, col = "#111827", font = 2)

legend(x = xr[2] + 0.05 * dx, y = yr[2] + 0.02 * dy,
       bty = "n", cex = 0.86, xjust = 0,
       legend = c(
         sprintf("Correct edges: %d", nrow(correct_edges)),
         sprintf("Flipped edges: %d", nrow(flipped_edges)),
         sprintf("False edges: %d", nrow(false_edges)),
         sprintf("Missing edges: %d", nrow(missing_edges))
       ),
       col = c("#1D4ED8", "#B45309", "#DC2626", adjustcolor("#6B7280", alpha.f = 0.70)),
       lty = c(1, 1, 1, 3), lwd = c(2.35, 1.75, 1.65, 1.2), seg.len = 2.4)

dev.off()

# save edge-type counts
edge_types_path <- file.path(out_dir, "danube_edge_type_counts.csv")
edge_types <- data.frame(
  correct_directed = nrow(correct_edges),
  flipped_directed = nrow(flipped_edges),
  false_estimated = nrow(false_edges),
  missing_true = nrow(missing_edges)
)
write.csv(edge_types, edge_types_path, row.names = FALSE)

# save metrics table
metrics <- data.frame(
  TP_skel = TP_skel,
  FP_skel = FP_skel,
  FN_skel = FN_skel,
  precision_skel = precision_skel,
  recall_skel = recall_skel,
  F1_skel = F1_skel,
  correct_dir = correct_dir,
  flipped_dir = flipped_dir,
  unoriented = unoriented,
  correct_rate = correct_rate,
  flipped_rate = flipped_rate
)
metrics_path <- file.path(out_dir, "danube_eval_metrics.csv")
write.csv(metrics, metrics_path, row.names = FALSE)

cat("\nSaved files:\n")
cat("-", true_path, "\n")
cat("-", est_path, "\n")
cat("-", compare_path, "\n")
cat("-", overlay_path, "\n")
cat("-", edge_types_path, "\n")
cat("-", metrics_path, "\n")
