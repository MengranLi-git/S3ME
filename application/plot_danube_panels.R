#!/usr/bin/env Rscript
# Danube: two-panel overlay on the physical flow graph (QTree panel (c) dropped 2026-11-16), (a) S3ME with at most one child per node
# (outdeg_cap = 1; main result), (b) S3ME without this restriction, (c) QTree. S3ME at the defaults u = n^0.3, q0 = 0.05. Same encoding as plot_danube.R.
suppressPackageStartupMessages({ library(ggplot2); library(graphicalExtremes) })
root <- "/home/ubuntu/.openclaw/projects/S3ME"
for (f in c("s3me", "baselines", "eval_revision")) source(file.path(root, "R", paste0(f, ".R")))
X <- as.matrix(danube$data_clustered); n <- nrow(X)
info <- as.data.frame(danube$info); fe <- danube$flow_edges; p <- 31
Tg <- matrix(0, p, p); Tg[fe] <- 1
A0 <- run_s3me(X, u = n^0.3, q0 = 0.05)$dag > 0
stopifnot(identical(A0, readRDS(file.path(root, "results/app_danube_graphs.rds"))$S3ME > 0))
fits <- list(run_s3me(X, u = n^0.3, q0 = 0.05, outdeg_cap = 1)$dag > 0, A0)
lab <- function(name, A) { m <- metrics(Tg, A * 1); k <- sum(A & Tg > 0)
  sprintf("%s\n%d of %d edges correct, F1 %.2f", name, k, sum(A), m[["F1"]]) }
cat(lab("(a) S3ME", fits[[1]]), lab("(b) S3ME, unrestricted", fits[[2]]), sep = "\n")   # accuracy: console only, not in the figure
panels <- c("(a) S3ME", "(b) S3ME, unrestricted")

xy <- data.frame(id = 1:p, x = info$Long, y = info$Lat)
xy$x <- xy$x * cos(48 * pi / 180)                                                       # equal-scale display coordinates
for (pr in list(c(1, 13), c(24, 25), c(28, 29))) {                                     # pull crowded stations apart for display
  v <- c(xy$x[pr[2]] - xy$x[pr[1]], xy$y[pr[2]] - xy$y[pr[1]]); r <- sqrt(sum(v^2)); push <- (0.12 - r) / 2 * v / r
  xy[pr[1], c("x", "y")] <- xy[pr[1], c("x", "y")] - push; xy[pr[2], c("x", "y")] <- xy[pr[2], c("x", "y")] + push }
seg <- function(d, shrink = 0.055) { d$x <- xy$x[d$from]; d$y <- xy$y[d$from]; d$xend <- xy$x[d$to]; d$yend <- xy$y[d$to]
  sh <- shrink / sqrt((d$xend - d$x)^2 + (d$yend - d$y)^2)                                  # stop arrows at the node
  d$x <- d$x + sh * (d$xend - d$x); d$y <- d$y + sh * (d$yend - d$y)
  d$xend <- d$xend - sh * (d$xend - d$x); d$yend <- d$yend - sh * (d$yend - d$y); d }
est <- ex <- riv <- nodes <- NULL
for (k in seq_along(fits)) {
  A <- fits[[k]]
  st <- ifelse(A[fe], "Downstream", ifelse(A[fe[, 2:1, drop = FALSE]], "Upstream", NA))
  d <- data.frame(from = fe[, 1], to = fe[, 2], status = st)[!is.na(st), ]
  d[d$status == "Upstream", c("from", "to")] <- d[d$status == "Upstream", c("to", "from")]   # draw estimated direction
  w <- which(A & Tg == 0 & t(Tg) == 0, arr.ind = TRUE)
  est <- rbind(est, cbind(seg(d), panel = panels[k]))
  if (nrow(w)) ex <- rbind(ex, cbind(seg(data.frame(from = w[, 1], to = w[, 2], status = "Not a flow edge")), panel = panels[k]))
  r <- data.frame(from = fe[, 1], to = fe[, 2], panel = panels[k])
  r$x <- xy$x[r$from]; r$y <- xy$y[r$from]; r$xend <- xy$x[r$to]; r$yend <- xy$y[r$to]; riv <- rbind(riv, r)
  nodes <- rbind(nodes, cbind(xy, panel = panels[k]))
}
for (d in c("est", "ex", "riv", "nodes")) assign(d, transform(get(d), panel = factor(panel, levels = panels)))
cols <- c("Downstream" = "#1d3557", "Upstream" = "#c9a27e", "Not a flow edge" = "#9a9a9a")
ar <- arrow(length = unit(1.1, "mm"), type = "closed", angle = 22)
g <- ggplot() +
  geom_segment(data = riv, aes(x, y, xend = xend, yend = yend, linewidth = "flow"), colour = "#b9d7ea", lineend = "round") +
  geom_curve(data = ex, aes(x, y, xend = xend, yend = yend, colour = status), linewidth = 0.3, linetype = "11", curvature = 0.32,
             arrow = arrow(length = unit(0.9, "mm"), type = "closed", angle = 22)) +
  geom_segment(data = subset(est, status == "Upstream"), aes(x, y, xend = xend, yend = yend, colour = status), linewidth = 0.45, arrow = ar) +
  geom_segment(data = subset(est, status == "Downstream"), aes(x, y, xend = xend, yend = yend, colour = status), linewidth = 0.55, arrow = ar) +
  geom_point(data = nodes, aes(x, y), shape = 21, size = 2.6, fill = "white", colour = "grey25", stroke = 0.35) +
  geom_text(data = nodes, aes(x, y, label = id), size = 1.3, colour = "grey15") +
  facet_wrap(~panel, nrow = 1) +
  scale_linewidth_manual(values = c(flow = 1.6), labels = c(flow = "flow edge"), name = "Flow graph") +
  scale_colour_manual(values = cols, breaks = names(cols), name = "Estimate",
                      labels = c("flow edge, downstream", "flow edge, upstream", "not a flow edge")) +
  coord_fixed(expand = TRUE) + theme_void(base_size = 8) +
  theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0.5, "mm"), legend.title = element_text(face = "bold", size = 7.5),
        legend.key.width = unit(7, "mm"), legend.key.height = unit(3, "mm"), legend.text = element_text(size = 7),
        legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-4, 0, 0, 0), legend.spacing.x = unit(1.5, "mm"),
        strip.text = element_text(size = 7, hjust = 0, lineheight = 1.05, margin = margin(0, 0, 2, 2)),
        panel.spacing = unit(3, "mm"), plot.margin = margin(1, 1, 1, 1)) +
  guides(linewidth = guide_legend(order = 1, nrow = 1, title.position = "left", override.aes = list(colour = "#b9d7ea")),
         colour = guide_legend(order = 2, nrow = 1, title.position = "left", override.aes = list(linetype = c(1, 1, 3), linewidth = c(0.55, 0.45, 0.3))))
out <- file.path(root, "results", "danube_compare.pdf")
ggsave(out, g, width = 5, height = 2.65, device = cairo_pdf)
ggsave(sub("pdf$", "png", out), g, width = 5, height = 2.65, dpi = 220)
cat(panels, sep = "\n")
