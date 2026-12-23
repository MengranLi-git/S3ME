#!/usr/bin/env Rscript
# S&P 500 tail network with the final S3ME implementation and default settings (u_n = n^0.3, m_lambda = 0.5,
# d_max = 10, gamma = 10). Data preparation as in the original application2.R (archived in Causal_discovery/_archive): losses -r,
# 2005-01 to 2025-03, stocks with < 5% missing days; remaining missing losses set to 0.
# Proxies: VIX, S&P 500 index loss, daily decline of the 10-year Treasury yield (-change, flight to quality);
# run_s3me() rank-transforms them like the losses and uses all three in both stages (fixed 2026-11-19).
# Methods: S3ME with the three proxies, S3ME without proxies, S3ME with the derived proxy, GES, EASE+CS, QTree, Scalings.
# No ground truth: we report edge counts, within-sector share against a label-permutation null, and
# moving-block bootstrap edge stability (block length 20 days). Usage: Rscript app_sp500.R <B> <cores>
suppressPackageStartupMessages({ library(parallel); library(igraph); library(pcalg); library(causalXtreme) })
root <- "/home/ubuntu/.openclaw/projects/S3ME"; app <- file.path(root, "application")
for (f in c("generators", "s3me", "baselines", "eval_revision", "scalings")) source(file.path(root, "R", paste0(f, ".R")))
args <- commandArgs(TRUE); B <- as.integer(args[1]); cores <- as.integer(args[2])
d <- read.csv(file.path(app, "data/sp500_returns_panel.csv")); d$date <- as.character(as.Date(d$date)); d <- d[!is.na(d$return), ]
vix <- read.csv(file.path(app, "data/vix.csv")); vix$VIX <- suppressWarnings(as.numeric(vix$VIXCLS))
gs <- read.csv(file.path(app, "data/sp500_returns_1995_2025.csv")); dg <- read.csv(file.path(app, "data/dgs10_change_1995_2025.csv"))
dates <- sort(unique(d$date[d$date >= "2005-01-01" & d$date %in% vix$observation_date[!is.na(vix$VIX)]]))
tick <- sort(unique(d$ticker)); L <- matrix(NA, length(dates), length(tick), dimnames = list(dates, tick))
L[cbind(match(d$date, dates), match(d$ticker, tick))[!is.na(match(d$date, dates)), ]] <- -d$return[!is.na(match(d$date, dates))]
L <- L[, colMeans(is.na(L)) < 0.05]
P <- cbind(VIX = vix$VIX[match(dates, vix$observation_date)], SP500_loss = -gs$return[match(dates, gs$date)],
           DGS10_decline = -dg$yield_change[match(dates, dg$date)])
ok <- complete.cases(P); L <- L[ok, ]; P <- P[ok, ]; L[is.na(L)] <- 0
n <- nrow(L); p <- ncol(L); cat("n =", n, " p =", p, "\n")
sl <- readLines(file.path(app, "sector_plot.R")); i0 <- grep("^sector_map <- c\\(", sl); i1 <- i0 - 1 + which(sl[i0:length(sl)] == ")")[1]
eval(parse(text = sl[i0:i1])); source(file.path(root, "application/sp500_sectors.R")); sector_map[names(sector_fix)] <- sector_fix
sec <- unname(sector_map[colnames(L)]); sec[is.na(sec)] <- "Unknown"
cat("sectors:\n"); print(table(sec))
within_share <- function(A) { e <- which(A > 0, arr.ind = TRUE); if (!nrow(e)) return(NA); mean(sec[e[, 1]] == sec[e[, 2]]) }
null_share <- function(A, R = 2000) { set.seed(1); e <- which(A > 0, arr.ind = TRUE)
  quantile(replicate(R, { s <- sample(sec); mean(s[e[, 1]] == s[e[, 2]]) }), c(0.5, 0.99)) }
summ <- function(meth, A, U = 0 * A, secs = NA) { Ad <- (A > 0) * 1; nl <- null_share(Ad)
  data.frame(method = meth, directed = sum(Ad), undirected = sum(U[upper.tri(U)] > 0), within = within_share(Ad),
             null_median = nl[1], null_99 = nl[2], max_out = max(rowSums(Ad)), max_in = max(colSums(Ad)), secs = secs) }
tm <- function(t0) as.numeric(difftime(Sys.time(), t0, units = "secs"))
if (is.na(args[3])) {                                                       # third argument "boot": bootstrap only
G <- list(); out <- NULL
t0 <- Sys.time(); r <- run_s3me(L, P = P); G$S3ME_proxy <- r$dag; out <- rbind(out, summ("S3ME, three proxies", r$dag, secs = tm(t0)))
cat("K =", r$settings$K, " candidate edges =", sum(r$skel_bin[upper.tri(r$skel_bin)] | t(r$skel_bin)[upper.tri(r$skel_bin)]), "\n")
t0 <- Sys.time(); r0 <- run_s3me(L); G$S3ME <- r0$dag; out <- rbind(out, summ("S3ME, no proxy", r0$dag, secs = tm(t0)))
t0 <- Sys.time(); rd <- run_s3me(L, use_proxy = TRUE); G$S3ME_derived <- rd$dag; out <- rbind(out, summ("S3ME, derived proxy", rd$dag, secs = tm(t0)))
Xp <- apply(L, 2, function(x) rank(x) / (n + 1)); Xp <- 1 / (1 - Xp)          # unit Pareto margins for the baselines
t0 <- Sys.time(); ord <- ease(dat = Xp, k = floor(n^0.4), both_tails = FALSE); A <- orient_by_order(r$skel_bin > 0, ord)
G$EASE <- A; out <- rbind(out, summ("EASE+CS", A, secs = tm(t0)))
t0 <- Sys.time(); g <- ges(new("GaussL0penObsScore", data = log(Xp))); M <- as(g$essgraph, "matrix") > 0
G$GES <- (M & !t(M)) * 1; out <- rbind(out, summ("GES", G$GES, (M & t(M)) * 1, secs = tm(t0)))
t0 <- Sys.time(); Aq <- tryCatch(qtree(Xp), error = function(e) NULL); if (!is.null(Aq)) { G$QTree <- Aq; out <- rbind(out, summ("QTree", Aq, secs = tm(t0))) }
t0 <- Sys.time(); sc <- scalings_threshold(Xp, deltas = 0.1); G$Scalings <- sc$dags[[1]]; out <- rbind(out, summ("Scalings", sc$dags[[1]], secs = tm(t0)))
dimnames_all <- function(A) { dimnames(A) <- list(colnames(L), colnames(L)); A }
saveRDS(lapply(G, dimnames_all), file.path(root, "results/app_sp500_graphs.rds"))
write.csv(out, file.path(root, "results/app_sp500_methods.csv"), row.names = FALSE); print(out, digits = 3)
} else G <- readRDS(file.path(root, "results/app_sp500_graphs.rds"))
if (B > 0) {                                                                # B = 0: skip the bootstrap
# moving-block bootstrap stability of S3ME (three proxies): share of estimated edges kept in >= half of the replicates
blk <- 20; nb <- ceiling(n / blk)
bs <- mclapply(seq_len(B), function(b) { set.seed(910000 + b); st <- sample.int(n - blk + 1, nb, TRUE)
  idx <- as.vector(outer(0:(blk - 1), st, `+`))[seq_len(n)]; rr <- run_s3me(L[idx, ], P = P[idx, ]); rr$dag > 0 }, mc.cores = cores)
freq <- Reduce(`+`, bs) / length(bs); A0 <- G$S3ME_proxy > 0
saveRDS(freq, file.path(root, "results/app_sp500_bootstrap.rds"))
cat("bootstrap B =", length(bs), " median freq of estimated edges", median(freq[A0]), " share with freq >= 0.5", mean(freq[A0] >= 0.5),
    " reversed freq median", median(t(freq)[A0]), "\n")
}
