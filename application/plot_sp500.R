# figure of the S3ME (three proxies) S&P 500 graph: nodes grouped by GICS sector around a circle
suppressPackageStartupMessages({ library(igraph); library(ggraph); library(ggplot2) })
root <- "/home/ubuntu/.openclaw/projects/S3ME"; app <- file.path(root, "application")
sl <- readLines(file.path(app, "sector_plot.R")); i0 <- grep("^sector_map <- c\\(", sl); i1 <- i0 - 1 + which(sl[i0:length(sl)] == ")")[1]
eval(parse(text = sl[i0:i1])); source(file.path(root, "application/sp500_sectors.R")); sector_map[names(sector_fix)] <- sector_fix
A <- readRDS(file.path(root, "results/app_sp500_graphs.rds"))$S3ME_proxy
g <- graph_from_adjacency_matrix(A, mode = "directed")
g <- delete_vertices(g, which(degree(g) == 0))
V(g)$sector <- unname(sector_map[V(g)$name]); V(g)$out <- degree(g, mode = "out")
lev <- c("Utilities", "Real Estate", "Financials", "Industrials", "Materials", "Energy",
         "Consumer Disc.", "Consumer Staples", "Health Care", "Info Tech", "Comm. Services")
lev <- lev[lev %in% V(g)$sector]
cols <- setNames(c("#D55E00", "#8C8C8C", "#009E73", "#CC79A7", "#56B4E9", "#E69F00",
                   "#7B3294", "#A6761D", "#7FBF3F", "#0072B2", "#8B0000")[seq_along(lev)], lev)
# sector blocks on a large circle; nodes of each sector on a small circle around its block centre
xy <- matrix(0, vcount(g), 2); nsec <- table(factor(V(g)$sector, lev))
for (k in seq_along(lev)) {
  id <- which(V(g)$sector == lev[k]); id <- id[order(-V(g)$out[id])]
  th <- 2 * pi * (k - 1) / length(lev); r <- 0.35 + 0.33 * sqrt(length(id))
  ph <- 2 * pi * (seq_along(id) - 1) / length(id)
  xy[id, ] <- cbind(5.6 * cos(th) + r * cos(ph) * (length(id) > 1), 5.6 * sin(th) + r * sin(ph) * (length(id) > 1))
}
cen <- t(sapply(V(g)$sector, function(s) { k <- match(s, lev); 5.6 * c(cos(2 * pi * (k - 1) / length(lev)), sin(2 * pi * (k - 1) / length(lev))) }))
ang <- atan2(xy[, 2] - cen[, 2], xy[, 1] - cen[, 1])
E(g)$within <- V(g)$sector[ends(g, E(g), names = FALSE)[, 1]] == V(g)$sector[ends(g, E(g), names = FALSE)[, 2]]
E(g)$col <- ifelse(E(g)$within, V(g)$sector[ends(g, E(g), names = FALSE)[, 1]], "cross")
p <- ggraph(g, layout = "manual", x = xy[, 1], y = xy[, 2]) +
  geom_edge_arc(aes(filter = !within), strength = 0.15, colour = "grey70", alpha = 0.45, width = 0.3,
                arrow = arrow(length = unit(1.3, "mm"), type = "closed"), end_cap = circle(2.2, "mm")) +
  geom_edge_arc(aes(filter = within, colour = col), strength = 0.3, alpha = 0.9, width = 0.5,
                arrow = arrow(length = unit(1.5, "mm"), type = "closed"), end_cap = circle(2.2, "mm"), show.legend = FALSE) +
  scale_edge_colour_manual(values = cols) +
  geom_node_point(aes(fill = sector, size = out), shape = 21, colour = "white", stroke = 0.4) +
  geom_node_text(aes(label = name), size = 2.1, colour = "grey15",
                 nudge_x = 0.3 * cos(ang), nudge_y = 0.3 * sin(ang)) +
  scale_fill_manual(values = cols, breaks = lev, name = NULL) +
  scale_size_continuous(range = c(1.6, 6), name = "Out-degree", breaks = c(1, 5, 10, 15)) +
  coord_fixed() + theme_void(base_size = 9) +
  theme(legend.position = "right", plot.margin = margin(4, 4, 4, 4)) +
  guides(fill = guide_legend(override.aes = list(size = 3.5), order = 1))
ggsave(file.path(root, "results", "sp500_dag_colored.pdf"), p, width = 8.5, height = 7, device = cairo_pdf)
