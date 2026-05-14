# ==============================================================================
# Extreme-DeFuSE Application — Danube River Network
# Uses: skeleton.R + orientation.R (final versions)
# ==============================================================================

library(glmnet)
library(igraph)
library(graphicalExtremes)

source("R/skeleton.R")
source("R/orientation.R")

# ==============================================================================
# 0. Data
# ==============================================================================
data(danube)
X <- danube$data_clustered
if (is.null(colnames(X))) colnames(X) <- paste0("V", 1:ncol(X))
n <- nrow(X)
p <- ncol(X)
cat("n =", n, ", p =", p, "\n")

# ==============================================================================
# 1. Hyperparameters
# ==============================================================================
q_conf   <- 0.9   # tail threshold for preprocessing
deg_cap  <- 10     # max degree per node in skeleton
indeg_cap <- 10     # max in-degree per node in orientation
gamma    <- 5.0    # EBIC hyperparameter

# ==============================================================================
# 2. Tail Preprocessing (new version)
# ==============================================================================
tail_out <- preprocess_tail(X, q_conf = q_conf)
Z <- tail_out$Z
S <- tail_out$S
k_exc <- nrow(Z)
cat("Tail sample size k_exc =", k_exc, "\n")

# ==============================================================================
# 3. Skeleton
# ==============================================================================
skel_out <- run_skeleton(Z, S,
                         deg_cap   = deg_cap,
                         lambda    = NULL,      # auto: sqrt(log(p+1)/k)
                         s_penalty = 0,
                         rule      = "OR")

skel_bin   <- skel_out$skel_bin
skel_score <- skel_out$skel_score

# Plot undirected skeleton
g_un <- graph_from_adjacency_matrix(skel_bin, mode = "undirected", diag = FALSE)
plot(g_un,
     layout         = layout_with_fr(g_un),
     vertex.size    = 10,
     vertex.label.cex = 0.8,
     vertex.color   = "lightblue",
     edge.arrow.size = 0.1,
     main           = "Extreme-DeFuSE Skeleton")

# ==============================================================================
# 4. Orientation (greedy tail DAG)
# ==============================================================================
res <- greedy_tail_dag(Z, S = S, W = NULL,
                       cand       = (skel_bin == 1),
                       score_type = "bic",
                       gamma      = gamma,
                       indeg_cap  = indeg_cap,
                       verbose    = TRUE)

A_hat <- res$adj * 1L

# ==============================================================================
# 5. Plot DAG
# ==============================================================================
g_dag <- graph_from_adjacency_matrix(A_hat, mode = "directed", diag = FALSE)

plot(g_dag,
     layout          = layout_with_fr(g_un),   # same layout as skeleton for comparison
     vertex.size     = 10,
     vertex.label.cex = 0.8,
     vertex.color    = "lightblue",
     edge.arrow.size = 0.1,
     main            = "Extreme-DeFuSE DAG")

# ==============================================================================
# 6. Save to PDF
# ==============================================================================
pdf("Danube_River_Network.pdf", width = 6, height = 6)
plot(g_dag,
     layout          = layout_with_fr(g_un),
     vertex.size     = 10,
     vertex.label.cex = 0.8,
     vertex.color    = "lightblue",
     edge.arrow.size = 0.1,
     main            = " ")
dev.off()

cat("Done. Edges in DAG:", sum(A_hat), "\n")

# ==============================================================================
# Evaluation: compare estimated graph to true Danube flow network
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. True DAG
# ------------------------------------------------------------------------------
p <- 31
A_true <- matrix(0, p, p)
edges <- rbind(
  c(12,11), c(11,10), c(10,9), c(9,8), c(8,7), c(7,6),
  c(6,5),   c(5,4),   c(4,3),  c(3,2), c(2,1),
  c(22,21), c(21,20), c(20,7),
  c(19,18), c(18,17), c(17,16), c(16,15), c(15,14), c(14,2),
  c(29,28), c(28,31), c(31,30), c(30,13), c(13,1),
  c(27,26), c(26,25), c(25,4),
  c(24,23), c(23,4)
)
for (i in 1:nrow(edges)) A_true[edges[i,1], edges[i,2]] <- 1

# ------------------------------------------------------------------------------
# 2. Skeleton comparison (undirected, upper.tri to avoid double-counting)
# ------------------------------------------------------------------------------
A_hat_bin <- (A_hat > 0) * 1L

skel_true <- (A_true   + t(A_true)   > 0) * 1
skel_hat  <- (A_hat_bin + t(A_hat_bin) > 0) * 1   # final DAG skeleton

ut <- upper.tri(skel_true)
TP_skel <- sum(skel_hat[ut] == 1 & skel_true[ut] == 1)
FP_skel <- sum(skel_hat[ut] == 1 & skel_true[ut] == 0)
FN_skel <- sum(skel_hat[ut] == 0 & skel_true[ut] == 1)

precision_skel <- TP_skel / (TP_skel + FP_skel)
recall_skel    <- TP_skel / (TP_skel + FN_skel)
F1_skel        <- 2 * precision_skel * recall_skel / (precision_skel + recall_skel)

cat("=== Skeleton (undirected) ===\n")
cat("TP:", TP_skel, " FP:", FP_skel, " FN:", FN_skel, "\n")
cat("Precision:", round(precision_skel, 3), "\n")
cat("Recall:",    round(recall_skel,    3), "\n")
cat("F1:",        round(F1_skel,        3), "\n")

# ------------------------------------------------------------------------------
# 3. Orientation accuracy (among skeleton TP edges)
# ------------------------------------------------------------------------------

correct_dir <- sum(A_hat_bin == 1 & A_true == 1)          # same direction
flipped_dir <- sum(A_hat_bin == 1 & t(A_true) == 1)       # reversed direction
unoriented  <- TP_skel - correct_dir - flipped_dir         # neither direction estimated

cat("\n=== Orientation (among skeleton TP) ===\n")
cat("Correct direction:", correct_dir, "/", TP_skel, "=",
    round(correct_dir / TP_skel, 3), "\n")
cat("Flipped direction:", flipped_dir, "/", TP_skel, "=",
    round(flipped_dir / TP_skel, 3), "\n")
cat("Unoriented:",        unoriented,  "/", TP_skel, "\n")
