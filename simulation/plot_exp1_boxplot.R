# ==============================================================================
# Experiment 1 (m=1) Figure Generation Code
# ==============================================================================
# This script generates publication-quality figures for Experiment 1
# with m=1 and p = 20, 50, 100, 200
# ==============================================================================

library(ggplot2)
library(scales)  # For better axis formatting

# Set up output directory
figures_dir <- getwd()

# Define common theme for all plots
theme_publication <- function(base_size = 12) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.border = element_rect(colour = "black", size = 0.5),
      axis.line = element_line(colour = "black"),
      axis.text = element_text(size = 10, colour = "black"),
      axis.title = element_text(size = 11, face = "bold"),
      legend.position = "right",
      legend.title = element_text(face = "bold"),
      legend.text = element_text(size = 9),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 12)
    )
}

# Define color palette (colorblind-friendly)
colors <- c(
  "S3ME" = "#1f78b4",
  "S3ME_skeleton" = "#33a02c",
  "S3ME (orientation)" = "#a6cee3",
  "EASE" = "#e31a1c",
  "FGES" = "#ff7f00"
)

# ==============================================================================
# Data: p values and results for m=1
# ==============================================================================

p_values <- c(20, 50, 100, 200)

# F1 Score (Orientation)
f1_s3me <- c(0.950, 0.856, 0.804, 0.659)
f1_ease <- c(0.814, 0.695, 0.598, 0.501)

# CFR
cfr_s3me_skeleton <- c(0.919, 0.529, 0.199, 0.078)
cfr_s3me_orientation <- c(0.000, 0.000, 0.000, 0.000)
cfr_ease <- c(0.919, 0.529, 0.199, 0.078)

# Pruning Precision (S3ME only)
pruning_precision <- c(0.995, 0.986, 0.997, 0.984)

# SHD (Orientation)
shd_s3me <- c(1.7, 12.0, 32.1, 101.0)
shd_ease <- c(6.8, 26.9, 67.0, 154.5)
shd_fges <- c(13.6, 86.8, 376.6, 1544.4)

# ==============================================================================
# Plot 1: F1 Score Comparison (Orientation Phase)
# ==============================================================================

f1_data <- data.frame(
  p = factor(p_values),
  S3ME = f1_s3me,
  EASE = f1_ease
)

f1_data_long <- reshape2::melt(f1_data, id.vars = "p", variable.name = "Method",
                                value.name = "F1")

plot_f1 <- ggplot(f1_data_long, aes(x = p, y = F1, colour = Method, group = Method)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 3, shape = 16) +
  scale_y_continuous(limits = c(0.4, 1.0), breaks = seq(0.4, 1.0, 0.1)) +
  scale_colour_manual(values = colors) +
  labs(
    title = "F1 Score Comparison (Orientation Phase)",
    x = "Number of Variables (p)",
    y = "F1 Score"
  ) +
  theme_publication()

ggsave(file.path(figures_dir, "exp1_f1_comparison.pdf"),
       plot_f1, width = 6, height = 4, device = "pdf")

cat("Generated: exp1_f1_comparison.pdf\n")

# ==============================================================================
# Plot 2: Confounding False Positive Rate (CFR)
# ==============================================================================

cfr_data <- data.frame(
  p = factor(p_values),
  S3ME_skeleton = cfr_s3me_skeleton,
  `S3ME (orientation)` = cfr_s3me_orientation,
  EASE = cfr_ease
)

cfr_data_long <- reshape2::melt(cfr_data, id.vars = "p", variable.name = "Method",
                                  value.name = "CFR")

plot_cfr <- ggplot(cfr_data_long, aes(x = p, y = CFR, colour = Method, group = Method)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 3, shape = 16) +
  scale_y_continuous(limits = c(0, 1.0), breaks = seq(0, 1.0, 0.2)) +
  scale_colour_manual(values = colors) +
  labs(
    title = "Confounding False Positive Rate (CFR)",
    x = "Number of Variables (p)",
    y = "CFR"
  ) +
  theme_publication()

ggsave(file.path(figures_dir, "exp1_cfr_comparison.pdf"),
       plot_cfr, width = 6, height = 4, device = "pdf")

cat("Generated: exp1_cfr_comparison.pdf\n")

# ==============================================================================
# Plot 3: S3ME Pruning Precision
# ==============================================================================

pruning_data <- data.frame(
  p = factor(p_values),
  S3ME = pruning_precision
)

plot_pruning <- ggplot(pruning_data, aes(x = p, y = S3ME, group = 1)) +
  geom_line(linewidth = 0.8, colour = colors["S3ME"]) +
  geom_point(size = 3, shape = 16, colour = colors["S3ME"]) +
  scale_y_continuous(limits = c(0.98, 1.0), breaks = seq(0.98, 1.0, 0.005)) +
  labs(
    title = "S3ME Pruning Precision",
    x = "Number of Variables (p)",
    y = "Pruning Precision"
  ) +
  theme_publication()

ggsave(file.path(figures_dir, "exp1_pruning_precision.pdf"),
       plot_pruning, width = 5, height = 4, device = "pdf")

cat("Generated: exp1_pruning_precision.pdf\n")

# ==============================================================================
# Plot 4: Structural Hamming Distance (SHD)
# ==============================================================================

shd_data <- data.frame(
  p = factor(p_values),
  `S3ME (orientation)` = shd_s3me,
  EASE = shd_ease,
  FGES = shd_fges
)

shd_data_long <- reshape2::melt(shd_data, id.vars = "p", variable.name = "Method",
                                  value.name = "SHD")

plot_shd <- ggplot(shd_data_long, aes(x = p, y = SHD, colour = Method, group = Method)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 3, shape = 16) +
  scale_y_continuous(limits = c(0, 1600), breaks = seq(0, 1600, 400)) +
  scale_colour_manual(values = colors) +
  labs(
    title = "Structural Hamming Distance (SHD)",
    x = "Number of Variables (p)",
    y = "SHD"
  ) +
  theme_publication()

ggsave(file.path(figures_dir, "exp1_shd_comparison.pdf"),
       plot_shd, width = 6, height = 4, device = "pdf")

cat("Generated: exp1_shd_comparison.pdf\n")

# ==============================================================================
# Summary
# ==============================================================================

cat("\n========================================\n")
cat("All figures generated successfully!\n")
cat("========================================\n")
cat("Files created:\n")
cat("  - exp1_f1_comparison.pdf\n")
cat("  - exp1_cfr_comparison.pdf\n")
cat("  - exp1_pruning_precision.pdf\n")
cat("  - exp1_shd_comparison.pdf\n")
cat("========================================\n")
