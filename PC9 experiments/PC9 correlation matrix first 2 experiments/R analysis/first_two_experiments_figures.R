# First two experiments — replicate correlations and manuscript figures
# Run from the project root: Rscript first_two_experiments_figures.R
# Inputs: data/; outputs: results/. See README.md.

# 1. Configuration -----------------------------------------------------------

input_dir <- "data"
output_dir <- "results"
dpi <- 600
colour_limits <- c(0, 1)  # Fixed bounds from the original First two experiments script.
axis_divisor <- 1000  # Rescales axis labels only; the data remain unchanged.
manual_breaks <- seq(0, 13000, by = 2000)  # Original Tram/Pem tick positions.

palette <- c(
  "#FDE725", "#E2E85A", "#BFE15A", "#95D98B",
  "#6FCFD2", "#37A6C6", "#3B6FB6", "#4A2384"
)

replicate_file <- "first 2 exp_selected barcodes for figure_normalized_barcodes_new order_wo ctr.csv"
group_file <- "first 2 exp_selected barcodes for figure_normalized_barcodes_wo ctr.csv"

# One row per figure: add a file here to extend the loop.
pair_jobs <- data.frame(
  input = paste0(
    "first 2 exp_selected barcodes for figure_normalized_barcodes_",
    c("one rep_wo ctr", "ctr", "osi", "tram", "pem"), ".csv"
  ),
  output = paste0(
    "Matrix + Distribution ",
    c("circle wo ctr", "Ctr", "Osi", "Tram", "Pem"), ".png"
  ),
  width_cm = c(13, rep(15, 4)),
  circle_size = c(15, rep(15, 4)),
  axis_min = c(-1, 0, 0, 0, 0),
  axis_max = c(14000, 3000, 17000, 10000, 10000),
  fixed_breaks = c(FALSE, FALSE, FALSE, TRUE, TRUE),
  # Preserve the original missing-value policy, including differences between panels.
  upper_use = c("pairwise.complete.obs", rep("everything", 4)),
  stringsAsFactors = FALSE
)

required_packages <- c("ggplot2", "GGally")
missing_packages <- required_packages[!vapply(
  required_packages, requireNamespace, logical(1), quietly = TRUE
)]
if (length(missing_packages)) {
  stop("Packages to install: ", paste(missing_packages, collapse = ", "))
}
library(ggplot2)

input_files <- unique(c(replicate_file, group_file, pair_jobs$input))
missing_files <- input_files[!file.exists(file.path(input_dir, input_files))]
if (length(missing_files)) {
  stop("Files missing from ", input_dir, " :\n", paste(missing_files, collapse = "\n"))
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Data import -------------------------------------------------------------

validate_numeric <- function(values, context) {
  if (nrow(values) < 2L || ncol(values) < 2L) {
    stop(context, ": at least two rows and two numeric columns are required.")
  }
  if (!all(vapply(values, is.numeric, logical(1)))) {
    stop(context, ": non-numeric columns; check the CSV format.")
  }
  if (any(is.infinite(as.matrix(values)))) {
    stop(context, ": infinite values are not allowed.")
  }
  values
}

read_barcode_data <- function(filename, decimal_mark = ",") {
  values <- read.csv(
    file.path(input_dir, filename), sep = ";", dec = decimal_mark,
    stringsAsFactors = FALSE,
    check.names = TRUE  # Use the same column-name sanitization as the original script.
  )
  # First column: barcode identifiers, excluded from correlation calculations.
  values <- values[, -1, drop = FALSE]
  validate_numeric(values, filename)
}

read_group_data <- function(filename) {
  raw <- read.csv2(
    file.path(input_dir, filename), header = FALSE, row.names = 1,
    stringsAsFactors = FALSE, check.names = FALSE
  )
  metadata_rows <- c("Condition", "Groupe")
  if (!all(metadata_rows %in% rownames(raw))) {
    stop(filename, ": rows named 'Condition' and 'Groupe' are required.")
  }
  groups <- as.character(unlist(raw["Groupe", ], use.names = FALSE))
  if (anyNA(groups) || any(!nzchar(trimws(groups)))) {
    stop(filename, ": every replicate must have a group assignment.")
  }
  biological_rows <- !rownames(raw) %in% metadata_rows
  bio <- raw[biological_rows, , drop = FALSE]
  # Preserve the original as.numeric() conversion (decimal points).
  # Reject invalid text instead of silently carrying parsing failures as NA.
  bio[] <- lapply(bio, function(column) {
    text <- trimws(as.character(column))
    values <- suppressWarnings(as.numeric(text))
    missing <- is.na(column) | text %in% c("", "NA", "NaN")
    if (any(is.na(values) & !missing)) {
      stop(filename, ": invalid biological measurement; decimal points are required.")
    }
    values
  })
  list(bio = validate_numeric(bio, filename), groups = groups)
}

# 3. Fisher-transformed group means ------------------------------------------

fisher_group_mean <- function(bio, groups) {
  correlation <- cor(bio, method = "pearson", use = "everything")
  # Preserve the original convention: exclude ALL correlations exactly equal to +/-1,
  # including off-diagonal entries. Replicate pairs are not weighted.
  correlation[abs(correlation) >= 1] <- NA_real_
  z <- atanh(correlation)
  group_names <- unique(groups)
  indices <- lapply(group_names, function(group) which(groups == group))
  z_mean <- matrix(
    NA_real_, length(group_names), length(group_names),
    dimnames = list(group_names, group_names)
  )
  for (i in seq_along(indices)) {
    for (j in seq_along(indices)) {
      block <- z[indices[[i]], indices[[j]], drop = FALSE]
      if (!all(is.na(block))) z_mean[i, j] <- mean(block, na.rm = TRUE)
    }
  }
  tanh(z_mean)
}

# 4. Shared plotting functions -----------------------------------------------

circle_matrix <- function(correlation, colours, limits = NULL,
                          point_size = 8.5, show_labels = TRUE, block_size = NULL) {
  long <- as.data.frame(as.table(correlation), responseName = "r")
  p <- ggplot(long, aes(Var1, Var2)) +
    geom_point(data = long[!is.na(long$r), ], aes(fill = r),
               shape = 21, size = point_size, colour = "black", stroke = 0) +
    scale_x_discrete(position = "top") +
    scale_y_discrete(limits = rev(levels(long$Var2)), position = "right") +
    scale_fill_gradientn(colours = colours, limits = limits) +
    coord_fixed() +
    theme_minimal() +
    theme(
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.7),
      axis.ticks = element_line(colour = "black"),
      axis.ticks.length = grid::unit(0.15, "cm"),
      axis.title = element_blank()
    )
  if (show_labels) {
    p <- p + theme(
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, size = 6),
      axis.text.y = element_text(size = 6)
    )
  } else {
    p <- p + theme(axis.text = element_blank())
  }
  if (!is.null(block_size) && ncol(correlation) > block_size) {
    separators <- seq(block_size + 0.5, ncol(correlation), by = block_size)
    p <- p +
      geom_vline(xintercept = separators, linewidth = 0.3) +
      geom_hline(yintercept = separators, linewidth = 0.3)
  }
  p
}

pair_matrix <- function(values, colours, limits, axis_min, axis_max,
                        circle_size = 15, axis_breaks = waiver(),
                        upper_use = "everything", axis_divisor = 1000) {
  # Local panel functions keep the settings specific to each figure.
  upper_panel <- function(data, mapping, ...) {
    x <- GGally::eval_data_col(data, mapping$x)
    y <- GGally::eval_data_col(data, mapping$y)
    r <- cor(x, y, method = "pearson", use = upper_use)
    ggplot(data.frame(x = 1, y = 1, r = r), aes(x, y)) +
      geom_point(aes(fill = r), shape = 21, size = circle_size,
                 colour = "black", stroke = 0) +
      scale_fill_gradientn(colours = colours, limits = limits) +
      theme_void() + theme(legend.position = "none")
  }
  lower_panel <- function(data, mapping, ...) {
    x <- GGally::eval_data_col(data, mapping$x)
    y <- GGally::eval_data_col(data, mapping$y)
    r <- cor(x, y, method = "pearson", use = "pairwise.complete.obs")
    ggplot(data.frame(x = x, y = y, r = r), aes(x, y)) +
      geom_point(aes(colour = r), alpha = 0.5, size = 0.8) +
      scale_colour_gradientn(colours = colours, limits = limits) +
      scale_x_continuous(limits = c(axis_min, axis_max), breaks = axis_breaks,
                         labels = function(v) v / axis_divisor) +
      scale_y_continuous(limits = c(axis_min, axis_max), breaks = axis_breaks,
                         labels = function(v) v / axis_divisor) +
      theme_bw() +
      theme(
        axis.text = element_text(size = 9),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, size = 9),
        axis.title = element_blank(), legend.position = "none"
      )
  }
  GGally::ggpairs(
    values,
    upper = list(continuous = upper_panel),
    lower = list(continuous = lower_panel),
    diag = list(continuous = GGally::wrap("blankDiag"))
  )
}

save_figure <- function(plot, filename, width_cm) {
  # Always pass the plot object: last_plot() may refer to another figure.
  ggsave(
    file.path(output_dir, filename), plot = plot,
    width = width_cm, height = width_cm, units = "cm", dpi = dpi,
    bg = "white"
  )
}

# 5. Replicate correlation matrix --------------------------------------------

# The replicate CSV uses decimal points; the scatterplot CSVs use commas.
replicates <- read_barcode_data(replicate_file, decimal_mark = ".")
replicate_cor <- cor(replicates, method = "pearson", use = "everything")

replicate_plot <- circle_matrix(
  replicate_cor, palette, limits = colour_limits,
  point_size = 7, show_labels = FALSE, block_size = 4
)
save_figure(replicate_plot, "All rep correlation matrix.png", 20)

# 6. Fisher-transformed group mean matrix (computed once) --------------------

group_data <- read_group_data(group_file)
group_cor <- fisher_group_mean(group_data$bio, group_data$groups)
write.csv2(
  group_cor, file.path(output_dir, "Correlation_moyenne_par_condition wo ctr.csv"),
  row.names = TRUE
)
group_plot <- circle_matrix(group_cor, palette, limits = colour_limits)
save_figure(group_plot, "Circle correlation matrix wo ctr.png", 10)

# 7. Scatterplot matrices: one loop for all five files -----------------------
# These figures use the raw data in each CSV, rather than group_cor.

for (i in seq_len(nrow(pair_jobs))) {
  job <- pair_jobs[i, ]
  message("Figure: ", job$input)
  values <- read_barcode_data(job$input)
  plot <- pair_matrix(
    values, palette, limits = colour_limits,
    axis_min = job$axis_min, axis_max = job$axis_max,
    circle_size = job$circle_size,
    axis_breaks = if (job$fixed_breaks) manual_breaks else waiver(),
    upper_use = job$upper_use,
    axis_divisor = axis_divisor
  )
  save_figure(plot, job$output, job$width_cm)
}

# Record the R and package versions used for this run.
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
message("Done: outputs saved to ", normalizePath(output_dir))
