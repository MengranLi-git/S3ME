# ==============================================================================
# Complete sector mapping for all tickers in A_hat
# ==============================================================================

sector_map <- c(
  # Utilities
  AEP="Utilities", XEL="Utilities", DTE="Utilities",
  SO="Utilities",  PPL="Utilities", ES="Utilities",
  NI="Utilities",  EIX="Utilities", ETR="Utilities",
  FE="Utilities",  AES="Utilities", CMS="Utilities",
  EXC="Utilities",
  
  # Information Technology
  AMAT="Info Tech", LRCX="Info Tech", KLAC="Info Tech",
  NVDA="Info Tech", AAPL="Info Tech", MSFT="Info Tech",
  CSCO="Info Tech", HPQ="Info Tech",  MU="Info Tech",
  QCOM="Info Tech", TYL="Info Tech",  FFIV="Info Tech",
  GRMN="Info Tech", GEN="Info Tech",
  
  # Financials
  RF="Financials",   ZION="Financials", CB="Financials",
  TROW="Financials", BEN="Financials",  CFG="Financials",
  AIG="Financials",  AFL="Financials",  ALL="Financials",
  AMP="Financials",  AXP="Financials",  HIG="Financials",
  ICE="Financials",  MCO="Financials",  CME="Financials",
  TRV="Financials",
  
  # Real Estate
  FRT="Real Estate", PSA="Real Estate", EQR="Real Estate",
  IRM="Real Estate", SBAC="Real Estate", VNO="Real Estate",
  CBRE="Real Estate", WY="Real Estate",
  
  # Health Care
  ABT="Health Care",  BAX="Health Care",  BIIB="Health Care",
  BIO="Health Care",  DXCM="Health Care", ILMN="Health Care",
  UHS="Health Care",  ZBH="Health Care",
  
  # Consumer Discretionary
  AZO="Consumer Disc.", BBY="Consumer Disc.", BKNG="Consumer Disc.",
  DHI="Consumer Disc.", DLTR="Consumer Disc.", EXPE="Consumer Disc.",
  LEN="Consumer Disc.", LVS="Consumer Disc.", M="Consumer Disc.",
  MCD="Consumer Disc.", ORLY="Consumer Disc.", SBUX="Consumer Disc.",
  TTWO="Consumer Disc.", VFC="Consumer Disc.", WYNN="Consumer Disc.",
  ALK="Consumer Disc.",
  
  # Consumer Staples
  CHD="Consumer Staples", CLX="Consumer Staples", HSY="Consumer Staples",
  KMB="Consumer Staples", TAP="Consumer Staples",
  
  # Industrials
  CHRW="Industrials", CSX="Industrials",  CTAS="Industrials",
  EXPD="Industrials", FDX="Industrials",  ITW="Industrials",
  J="Industrials",    MMM="Industrials",  ODFL="Industrials",
  OSK="Industrials",  PCAR="Industrials", ROK="Industrials",
  MTD="Industrials",  GPC="Industrials",  PAYX="Industrials",
  A="Industrials",
  
  # Energy
  CF="Energy",  FCX="Energy",  MOS="Energy",
  NEM="Energy", VLO="Energy",  XOM="Energy",
  
  # Materials
  APD="Materials", CE="Materials",  NUE="Materials",
  PPG="Materials", VMC="Materials", EMN="Materials",
  SHW="Materials",
  
  # Communication Services
  SIRI="Comm. Services",
  
  # Misc
  MO="Consumer Staples"
)

# Assign sectors
node_tickers <- colnames(A_hat)
node_sectors <- ifelse(node_tickers %in% names(sector_map),
                       sector_map[node_tickers],
                       "Unknown")
names(node_sectors) <- node_tickers

cat("Sector distribution:\n")
print(sort(table(node_sectors), decreasing = TRUE))
cat("Unknown:", sum(node_sectors == "Unknown"), "\n")
if (any(node_sectors == "Unknown")) {
  cat("Still unknown:", paste(node_tickers[node_sectors == "Unknown"], collapse = ", "), "\n")
}

# ==============================================================================
# Sector colour mapping
# ==============================================================================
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

# ==============================================================================
# Plot
# ==============================================================================
pdf("application/sp500_dag_colored.pdf", width = 14, height = 12)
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
cat("Colored plot saved to application/sp500_dag_colored.pdf\n")
