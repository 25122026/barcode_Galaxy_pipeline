# Osimertinib time-course correlation matrix — standalone workflow
# Run from this project folder: Rscript time_course_osimertinib_correlation.R

# 1. Configuration -----------------------------------------------------------

input_file <- file.path("data", "time course_BC selected_normalized_osim.csv")
output_dir <- "results"
figure_file <- "osi mc.png"
block_size <- 4
horizontal_offset <- -1  # Preserve the original y-separator offset; review with data.
palette <- c(
  "#FDE725", "#E2E85A", "#BFE15A", "#95D98B",
  "#6FCFD2", "#37A6C6", "#3B6FB6", "#4A2384"
)

required_packages <- c("ggplot2", "scales")
missing_packages <- required_packages[!vapply(
  required_packages, requireNamespace, logical(1), quietly = TRUE
)]
if (length(missing_packages)) {
  stop("Packages to install: ", paste(missing_packages, collapse = ", "))
}
library(ggplot2)

# 2. Import and correlate sample columns -------------------------------------

if (!file.exists(input_file)) stop("Input file not found: ", input_file)
input <- read.csv(input_file, sep = ";", dec = ".", stringsAsFactors = FALSE)
# First column contains barcode identifiers; keep sample-column order unchanged.
values <- input[, -1, drop = FALSE]
if (nrow(values) < 2L || ncol(values) < 2L ||
    !all(vapply(values, is.numeric, logical(1)))) {
  stop("Expected at least two rows and two numeric sample columns after the identifier.")
}
if (any(is.infinite(as.matrix(values)))) stop("Infinite measurements are not allowed.")
correlation <- cor(values, method = "pearson", use = "everything")
long <- as.data.frame(as.table(correlation), responseName = "r")
n <- ncol(correlation)
separators <- if (n > block_size) seq(block_size + 0.5, n, by = block_size) else numeric(0)

# 3. Circle matrix -----------------------------------------------------------

figure <- ggplot(long, aes(Var1, Var2)) +
  # Constant circle size; undefined correlations remain blank, as originally.
  geom_point(data = long[!is.na(long$r), ], aes(fill = r),
             shape = 21, size = 6.5, colour = "black", stroke = 0) +
  geom_vline(xintercept = separators, linewidth = 0.3) +
  geom_hline(yintercept = separators + horizontal_offset, linewidth = 0.3) +
  scale_x_discrete(position = "top") +
  scale_y_discrete(limits = rev(levels(long$Var2)), position = "right") +
  scale_fill_gradientn(
    colours = palette, limits = c(0, 1), breaks = seq(1, 0, by = -0.2),
    labels = scales::label_number(accuracy = 0.01), name = "Correlation",
    guide = guide_colorbar(
      reverse = TRUE, direction = "horizontal", title.position = "top",
      title.hjust = 0.5, barwidth = grid::unit(3, "cm"),
      barheight = grid::unit(0.6, "cm")
    )
  ) +
  coord_fixed() +
  theme_minimal() +
  theme(
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.7),
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, size = 6),
    axis.text.y = element_text(size = 6),
    axis.ticks = element_line(colour = "black"),
    axis.ticks.length = grid::unit(0.15, "cm"),
    axis.title = element_blank(), legend.position = "bottom",
    legend.direction = "horizontal", legend.justification = "center",
    legend.text = element_text(size = 7, angle = 0, vjust = 0.5, hjust = 0.5)
  )

# 4. Export the plot, numeric matrix, and software versions -------------------

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(output_dir, figure_file), plot = figure,
       width = 20, height = 20, units = "cm", dpi = 600)
write.csv2(correlation, file.path(output_dir, "osimertinib_correlations.csv"), row.names = TRUE)
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
message("Done: outputs saved to ", normalizePath(output_dir))
