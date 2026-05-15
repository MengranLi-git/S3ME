# ==============================================================================
# Extreme-DeFuSE Application — SP500 Tail Risk Network
# ==============================================================================

set.seed(42)

library(glmnet)
library(igraph)

source("R/skeleton.R")
source("R/orientation.R")

# ==============================================================================
# STEP 1: Load data
# ==============================================================================
cat("=== STEP 1: Loading ===\n")

data <- read.csv("application/data/sp500_returns_panel.csv", stringsAsFactors = FALSE)
data$date   <- as.Date(data$date)
data$ticker <- as.character(data$ticker)
data$return <- as.numeric(data$return)
data <- data[!is.na(data$return), ]

vix <- read.csv("application/data/vix.csv", stringsAsFactors = FALSE)
vix$date <- as.Date(vix$observation_date)
vix$VIX  <- as.numeric(vix$VIXCLS)

gspc <- read.csv("application/data/sp500_returns_1995_2025.csv", stringsAsFactors = FALSE)
gspc$date <- as.Date(gspc$date)

dgs10 <- read.csv("application/data/dgs10_change_1995_2025.csv", stringsAsFactors = FALSE)
dgs10$date <- as.Date(dgs10$date)

data <- merge(data, vix[, c("date", "VIX")], by = "date", all.x = TRUE)
data <- data[!is.na(data$VIX), ]

cat("Stocks:", length(unique(data$ticker)), "\n")
cat("Days:",   length(unique(data$date)),   "\n")
cat("Range:",  paste(range(data$date), collapse = " to "), "\n")

# ==============================================================================
# STEP 2: Loss + wide matrix
# ==============================================================================
cat("\n=== STEP 2: Wide Matrix ===\n")

data$loss <- -data$return
tickers   <- unique(data$ticker)
dates     <- sort(unique(data$date))

loss_mat <- matrix(NA, nrow = length(dates), ncol = length(tickers),
                   dimnames = list(as.character(dates), tickers))
for (t in tickers) {
  sub <- data[data$ticker == t, c("date", "return")]
  loss_mat[as.character(sub$date), t] <- -sub$return
}
cat("Full loss matrix:", nrow(loss_mat), "x", ncol(loss_mat), "\n")

# ==============================================================================
# STEP 3: Clean — trim to 2005+ and remove stocks with >5% NA
# ==============================================================================
cat("\n=== STEP 3: Cleaning ===\n")

loss_mat <- loss_mat[rownames(loss_mat) >= "2005-01-01", ]
na_frac  <- colMeans(is.na(loss_mat))
keep     <- na_frac < 0.05
loss_mat <- loss_mat[, keep]

n <- nrow(loss_mat)
cat("After cleaning:", n, "x", ncol(loss_mat), "\n")
cat("Removed stocks:", sum(!keep), "\n")

# ==============================================================================
# STEP 4: Tail preprocessing + VIX + SP500 index loss as common factors
# ==============================================================================
cat("\n=== STEP 4: Tail preprocessing ===\n")

q_conf     <- 1 - n^0.7 / n
dates_char <- rownames(loss_mat)

# Three-factor matrix: VIX + SP500 loss + DGS10 daily change
P_three <- cbind(
  vix$VIX[match(dates_char, as.character(vix$date))],
  -gspc$return[match(dates_char, as.character(gspc$date))],
  dgs10$yield_change[match(dates_char, as.character(dgs10$date))]
)
colnames(P_three) <- c("VIX", "SP500_loss", "DGS10_change")

# Remove rows with any NA in the factors
complete_rows <- complete.cases(P_three)
cat("Removed NA rows:", sum(!complete_rows), "\n")

loss_mat  <- loss_mat[complete_rows, ]
P_three   <- P_three[complete_rows, ]
dates_char <- rownames(loss_mat)
n <- nrow(loss_mat)
cat("After cleaning: n =", n, "\n")

tail_out <- preprocess_tail(loss_mat, q_conf = q_conf, P = P_three)
colnames(P_three) <- c("VIX", "SP500_loss", "DGS10_change")
cat("NA check - VIX:", sum(is.na(P_three[,1])),
    " SP500:", sum(is.na(P_three[,2])),
    " DGS10:", sum(is.na(P_three[,3])), "\n")

tail_out <- preprocess_tail(loss_mat, q_conf = q_conf, P = P_three)
Z <- tail_out$Z
S <- tail_out$S   # k x 3 matrix
k <- nrow(Z)
p <- ncol(Z)
cat("Tail sample size k:", k, "(", round(k/n*100, 1), "% of n )\n")
cat("Z dimensions:", k, "x", p, "\n")
cat("S dimensions:", dim(S), "\n")

# ==============================================================================
# STEP 5: Skeleton (nodewise tail LASSO)
# ==============================================================================
cat("\n=== STEP 5: Skeleton ===\n")

deg_cap       <- 10
lambda_manual <- sqrt(log(p + 1) / k) * 5

skel_out <- run_skeleton(Z, S,
                         deg_cap   = deg_cap,
                         lambda    = lambda_manual,
                         s_penalty = 0,
                         rule      = "OR")

skel_bin   <- skel_out$skel_bin
skel_score <- skel_out$skel_score
colnames(skel_bin) <- rownames(skel_bin) <- colnames(Z)

n_skel_edges <- sum(skel_bin) / 2
cat("Skeleton edges:", n_skel_edges, "\n")
cat("Lambda used:", round(lambda_manual, 4), "\n")

# ==============================================================================
# STEP 6: Orientation (greedy tail DAG)
# ==============================================================================
cat("\n=== STEP 6: Orientation ===\n")

res <- greedy_tail_dag(Z, S = S, W = NULL,
                       cand       = (skel_bin == 1),
                       score_type = "bic",
                       gamma      = 10,
                       indeg_cap  = deg_cap,
                       verbose    = FALSE)

A_hat <- res$adj * 1L
rownames(A_hat) <- colnames(A_hat) <- colnames(Z)

n_dag_edges <- sum(A_hat)
cat("DAG edges:", n_dag_edges, "\n")

# ==============================================================================
# STEP 7: Network analysis
# ==============================================================================
cat("\n=== STEP 7: Network metrics ===\n")

g <- graph_from_adjacency_matrix(A_hat, mode = "directed", diag = FALSE)

network_df <- data.frame(
  ticker     = colnames(A_hat),
  out_degree = degree(g, mode = "out"),
  in_degree  = degree(g, mode = "in"),
  stringsAsFactors = FALSE
)

top_transmitters <- head(network_df[order(-network_df$out_degree), ], 10)
top_receivers    <- head(network_df[order(-network_df$in_degree),  ], 10)

cat("Top 10 transmitters:\n")
print(top_transmitters)
cat("Top 10 receivers:\n")
print(top_receivers)

# ==============================================================================
# STEP 8: Plot
# ==============================================================================
cat("\n=== STEP 8: Plot ===\n")

pdf("application/results/sp500_dag.pdf", width = 14, height = 12)
plot(g,
     vertex.label.cex = 0.5,
     vertex.size      = 4,
     vertex.color     = "lightblue",
     edge.arrow.size  = 0.2,
     layout           = layout_with_fr(g),
     main             = "Extreme-DeFuSE SP500 Tail Risk DAG")
dev.off()
cat("Plot saved.\n")

# Colored DAG (sector-based colors; mapping from sector_plot.R)
sector_map <- c(
  AEP="Utilities", XEL="Utilities", DTE="Utilities", SO="Utilities", PPL="Utilities", ES="Utilities",
  NI="Utilities", EIX="Utilities", ETR="Utilities", FE="Utilities", AES="Utilities", CMS="Utilities", EXC="Utilities",
  AMAT="Info Tech", LRCX="Info Tech", KLAC="Info Tech", NVDA="Info Tech", AAPL="Info Tech", MSFT="Info Tech",
  CSCO="Info Tech", HPQ="Info Tech", MU="Info Tech", QCOM="Info Tech", TYL="Info Tech", FFIV="Info Tech",
  GRMN="Info Tech", GEN="Info Tech",
  RF="Financials", ZION="Financials", CB="Financials", TROW="Financials", BEN="Financials", CFG="Financials",
  AIG="Financials", AFL="Financials", ALL="Financials", AMP="Financials", AXP="Financials", HIG="Financials",
  ICE="Financials", MCO="Financials", CME="Financials", TRV="Financials",
  FRT="Real Estate", PSA="Real Estate", EQR="Real Estate", IRM="Real Estate", SBAC="Real Estate", VNO="Real Estate",
  CBRE="Real Estate", WY="Real Estate",
  ABT="Health Care", BAX="Health Care", BIIB="Health Care", BIO="Health Care", DXCM="Health Care", ILMN="Health Care",
  UHS="Health Care", ZBH="Health Care",
  AZO="Consumer Disc.", BBY="Consumer Disc.", BKNG="Consumer Disc.", DHI="Consumer Disc.", DLTR="Consumer Disc.", EXPE="Consumer Disc.",
  LEN="Consumer Disc.", LVS="Consumer Disc.", M="Consumer Disc.", MCD="Consumer Disc.", ORLY="Consumer Disc.", SBUX="Consumer Disc.",
  TTWO="Consumer Disc.", VFC="Consumer Disc.", WYNN="Consumer Disc.", ALK="Consumer Disc.",
  CHD="Consumer Staples", CLX="Consumer Staples", HSY="Consumer Staples", KMB="Consumer Staples", TAP="Consumer Staples",
  CHRW="Industrials", CSX="Industrials", CTAS="Industrials", EXPD="Industrials", FDX="Industrials", ITW="Industrials",
  J="Industrials", MMM="Industrials", ODFL="Industrials", OSK="Industrials", PCAR="Industrials", ROK="Industrials",
  MTD="Industrials", GPC="Industrials", PAYX="Industrials", A="Industrials",
  CF="Energy", FCX="Energy", MOS="Energy", NEM="Energy", VLO="Energy", XOM="Energy",
  APD="Materials", CE="Materials", NUE="Materials", PPG="Materials", VMC="Materials", EMN="Materials", SHW="Materials",
  SIRI="Comm. Services", MO="Consumer Staples"
)

node_tickers <- colnames(A_hat)
node_sectors <- ifelse(node_tickers %in% names(sector_map), sector_map[node_tickers], "Unknown")
sector_colors <- c(
  "Utilities"        = "#E41A1C",
  "Info Tech"        = "#377EB8",
  "Financials"       = "#4DAF4A",
  "Health Care"      = "#FF7F00",
  "Consumer Disc."   = "#984EA3",
  "Consumer Staples" = "#A65628",
  "Industrials"      = "#F781BF",
  "Energy"           = "#FFFF33",
  "Real Estate"      = "#999999",
  "Materials"        = "#00CED1",
  "Comm. Services"   = "#8B0000",
  "Unknown"          = "#CCCCCC"
)
node_colors <- sector_colors[node_sectors]

pdf("application/results/sp500_dag_colored.pdf", width = 14, height = 12)
set.seed(42)
layout_fr <- layout_with_fr(g)
plot(g,
     vertex.color       = node_colors,
     vertex.size        = 6,
     vertex.label.cex   = 0.55,
     vertex.label.color = "black",
     edge.arrow.size    = 0.25,
     layout             = layout_fr,
     main               = "Extreme-DeFuSE SP500 Tail Risk DAG (by GICS sector)")
legend("bottomleft",
       legend = names(sector_colors),
       fill   = sector_colors,
       cex    = 0.75,
       bty    = "n",
       title  = "GICS Sector")
dev.off()
cat("Colored plot saved to application/results/sp500_dag_colored.pdf\n")

# ==============================================================================
# STEP 9: Save
# ==============================================================================
write.csv(network_df,              "application/results/sp500_network_metrics.csv", row.names = FALSE)
write.csv(as.data.frame(A_hat),    "application/results/sp500_dag_adjacency.csv",   row.names = TRUE)
write.csv(as.data.frame(skel_bin), "application/results/sp500_skeleton.csv",        row.names = TRUE)

cat("\n=== FINAL SUMMARY ===\n")
cat("Stocks (p):      ", p,            "\n")
cat("Tail obs (k):    ", k,            "\n")
cat("k/n:             ", round(k/n, 3),"\n")
cat("Skeleton edges:  ", n_skel_edges, "\n")
cat("DAG edges:       ", n_dag_edges,  "\n")
cat("Top 5 transmitters:", paste(top_transmitters$ticker[1:5], collapse = ", "), "\n")
cat("Top 5 receivers:   ", paste(top_receivers$ticker[1:5],    collapse = ", "), "\n")
