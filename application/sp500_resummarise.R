# recompute within-sector shares from the saved graphs with the corrected sector map
root <- "/home/ubuntu/.openclaw/projects/S3ME"; app <- file.path(root, "application")
sl <- readLines(file.path(app, "sector_plot.R")); i0 <- grep("^sector_map <- c\\(", sl); i1 <- i0 - 1 + which(sl[i0:length(sl)] == ")")[1]
eval(parse(text = sl[i0:i1])); source(file.path(root, "application/sp500_sectors.R")); sector_map[names(sector_fix)] <- sector_fix
G <- readRDS(file.path(root, "results/app_sp500_graphs.rds")); sec <- unname(sector_map[rownames(G[[1]])]); print(table(sec))
null_share <- function(A, R = 2000) { set.seed(1); e <- which(A > 0, arr.ind = TRUE)
  quantile(replicate(R, { s <- sample(sec); mean(s[e[, 1]] == s[e[, 2]]) }), c(0.5, 0.99)) }
out <- t(sapply(G, function(A) { D <- (A > 0) & !(t(A) > 0); e <- which(A > 0, arr.ind = TRUE)
  c(directed = sum(D), within = mean(sec[e[, 1]] == sec[e[, 2]]), null_share(A)) }))
print(round(out, 3))
A <- G$S3ME_proxy; e <- which(A > 0, arr.ind = TRUE); s1 <- sec[e[, 1]]; s2 <- sec[e[, 2]]; nm <- rownames(A)
print(sort(table(s1[s1 == s2]), decreasing = TRUE))
x <- s1 != s2; pr <- paste(s1, "->", s2)[x]; ed <- paste0(nm[e[x, 1]], ">", nm[e[x, 2]])
for (k in names(sort(table(pr), decreasing = TRUE))[1:7]) cat(k, ":", ed[pr == k], "\n")
