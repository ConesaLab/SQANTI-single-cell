#!/usr/env/bin Rscript

######################################################
##### SQANTI single-cell reads report generation #####
######################################################

### Author: Juan Francisco Cervilla & Carlos Blanco

#********************** Packages

suppressWarnings(suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(forcats)
  library(grid)
  library(gridExtra)
  library(rmarkdown)
  library(scales)
  library(data.table)
}))

# Prevent Rplots.pdf generation
pdf(NULL)

#********************** Taking arguments from python script

args <- commandArgs(trailingOnly = TRUE)
class.file <- args[1]
junc.file <- args[2]
report.format <- args[3]
outputPathPrefix <- args[4]
mode <- args[5]

# Initialize ignore_cell_summary flag
ignore_cell_summary <- FALSE
include_ORF <- FALSE
CAGE_peak <- FALSE
polyA_motif_list <- FALSE
cell_summary_path <- NULL
clustering_path <- NULL
cell_filter_reasons_path <- NULL
input_cell_summary_path <- NULL
isoform_filter_reasons_path <- NULL
ml_dir <- NULL
rescue_input_path <- NULL
rescue_table_path <- NULL
rescue_mode <- NULL
rescue_candidates_path <- NULL
ref_gtf_path <- NULL

# Check for optional arguments
if (length(args) > 5) {
  i <- 6
  while (i <= length(args)) {
    arg <- args[i]
    if (arg == "--ignore_cell_summary") {
      ignore_cell_summary <- TRUE
      i <- i + 1
      next
    }
    if (arg == "--include_ORF") {
      include_ORF <- TRUE
      i <- i + 1
      next
    }
    if (arg == "--CAGE_peak") {
      CAGE_peak <- TRUE
      i <- i + 1
      next
    }
    if (arg == "--polyA_motif_list") {
      polyA_motif_list <- TRUE
      i <- i + 1
      next
    }
    if (arg == "--cell_summary") {
      if ((i + 1) <= length(args)) {
        cell_summary_path <- args[i + 1]
        i <- i + 2
        next
      } else {
        stop("--cell_summary requires a path argument")
      }
    }
    if (arg == "--cell_filter_reasons") {
      if ((i + 1) <= length(args)) {
        cell_filter_reasons_path <- args[i + 1]
        i <- i + 2
        next
      } else {
        stop("--cell_filter_reasons requires a path argument")
      }
    }
    if (arg == "--input_cell_summary") {
      if ((i + 1) <= length(args)) {
        input_cell_summary_path <- args[i + 1]
        i <- i + 2
        next
      } else {
        stop("--input_cell_summary requires a path argument")
      }
    }
    if (arg == "--isoform_filter_reasons") {
      if ((i + 1) <= length(args)) {
        isoform_filter_reasons_path <- args[i + 1]
        i <- i + 2
        next
      } else {
        stop("--isoform_filter_reasons requires a path argument")
      }
    }
    if (arg == "--ml_dir") {
      if ((i + 1) <= length(args)) {
        ml_dir <- args[i + 1]
        i <- i + 2
        next
      } else {
        stop("--ml_dir requires a path argument")
      }
    }
    if (arg == "--rescue_input") {
      if ((i + 1) <= length(args)) {
        rescue_input_path <- args[i + 1]
        i <- i + 2
        next
      } else {
        stop("--rescue_input requires a path argument")
      }
    }
    if (arg == "--rescue_candidates") {
      if ((i + 1) <= length(args)) {
        rescue_candidates_path <- args[i + 1]
        i <- i + 2
        next
      } else {
        stop("--rescue_candidates requires a path argument")
      }
    }
    if (arg == "--rescue_mode") {
      if ((i + 1) <= length(args)) {
        rescue_mode <- args[i + 1]
        i <- i + 2
        next
      } else {
        stop("--rescue_mode requires a value")
      }
    }
    if (arg == "--rescue_table") {
      if ((i + 1) <= length(args)) {
        rescue_table_path <- args[i + 1]
        i <- i + 2
        next
      } else {
        stop("--rescue_table requires a path argument")
      }
    }
    if (arg == "--clustering") {
      if ((i + 1) <= length(args)) {
        clustering_path <- args[i + 1]
        i <- i + 2
        next
      } else {
        stop("--clustering requires a path argument")
      }
    }
    if (arg == "--refGTF") {
      if ((i + 1) <= length(args)) {
        ref_gtf_path <- args[i + 1]
        i <- i + 2
        next
      } else {
        stop("--refGTF requires a path argument")
      }
    }
    i <- i + 1
  }
}

# Validate arguments
if (length(args) < 5) {
  stop("Incorrect number of arguments! Required: [classification file] [junc file] [report format] [outputPathPrefix] [mode]. Abort!")
}

if (!(report.format %in% c("pdf", "html", "both"))) {
  stop("Report format needs to be: pdf, html, or both. Abort!")
}

# Validate mode argument
if (!(mode %in% c("reads", "isoforms"))) {
  stop("Mode needs to be: reads or isoforms. Abort!")
}

# entity_*: the thing measured (a length, exons, a class). count_*: the unit counted in a
# cell -- one read in reads mode, summed FL in isoforms mode.
if (mode == "isoforms") {
  entity_label <- "Transcript"
  entity_label_plural <- "Transcripts"
  count_label <- "Count"
  count_label_plural <- "Counts"
  count_axis_label <- "Counts"
  count_bins_label <- "Count Bins"
} else {
  entity_label <- "Read"
  entity_label_plural <- "Reads"
  count_label <- "Read"
  count_label_plural <- "Reads"
  count_axis_label <- "Reads, count"
  count_bins_label <- "Read Count Bins"
}
count_label_lower <- tolower(count_label)
count_label_plural_lower <- tolower(count_label_plural)

# The "everything pooled" pane of the by-category dropdowns, for lengths and for count
# shares. Also the list KEY for those panes, so the Rmd has to look them up the same way.
all_entities_label <- paste("All", entity_label_plural)
all_counts_label <- paste("All", count_label_plural)

# Print cell summary saving status
if (ignore_cell_summary) {
  print("Cell summary table will not be saved (--ignore_cell_summary flag is active).")
} else {
  print("Cell summary table will be saved.")
}

# Call the function with the appropriate Save parameter
save_option <- ifelse(ignore_cell_summary, "N", "Y")

# Define column names based on mode
if (mode == "isoforms") {
  count_col <- "Counts_in_cell"
  no_mono_col <- "total_counts_no_monoexon"
} else {
  count_col <- "Reads_in_cell"
  no_mono_col <- "total_reads_no_monoexon"
}

# Generate output file names with full paths
cell_summary_output <- file.path(paste0(outputPathPrefix, "_SQANTI_cell_summary"))
report_output <- file.path(paste0(outputPathPrefix, "_SQANTI_sc_report_", mode))
# --clustering when given, otherwise the pipeline's layout. The fallback is what an
# ad-hoc render relies on; honouring the argument is what lets the caller point at a
# clustering run that does not sit next to the report's own output.
clustering_output <- if (!is.null(clustering_path)) {
  clustering_path
} else {
  file.path(dirname(outputPathPrefix), "clustering", "umap_results.csv")
}

# Define standard colors
fill_color_orange <- "#CC6633"

# Check for clustering results
gg_umap <- NULL
if (file.exists(clustering_output)) {
  print(paste("Found clustering results at:", clustering_output))
  tryCatch(
    {
      umap_df <- read.csv(clustering_output)
      umap_df$Cluster <- as.factor(umap_df$Cluster)

      gg_umap <- ggplot(umap_df, aes(x = UMAP_1, y = UMAP_2, color = Cluster)) +
        geom_point(alpha = 0.6, size = 0.5) +
        theme_classic() +
        labs(title = "UMAP Projection", x = "UMAP 1", y = "UMAP 2") +
        theme(
          plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
          axis.title = element_text(size = 18),
          axis.text.x = element_text(size = 16),
          axis.text.y = element_text(size = 16),
          legend.text = element_text(size = 14),
          legend.title = element_text(size = 16, face = "bold"),
          legend.position = "right"
        ) +
        guides(color = guide_legend(override.aes = list(size = 3, alpha = 1)))
    },
    error = function(e) {
      print(paste("Error reading clustering results:", e$message))
    }
  )
} else {
  print("No clustering results found.")
}

# ----------------------------------------------------------------
# Helper Functions (Global Scope)
# ----------------------------------------------------------------

# Helper: pivot selected columns to long and return factor-ordered long df
pivot_long <- function(df, cols) {
  out <- pivot_longer(df, cols = all_of(cols), names_to = "Variable", values_to = "Value") %>%
    select(Variable, Value)
  out$Variable <- factor(out$Variable, levels = cols)
  out
}

# Text copy for tableGrob only: the HTML tables read the same data frames and sort on
# the numbers, so those must stay numeric.
# Per-cell junction counts by type, from the cell summary: in isoforms mode the junctions
# file's CB field lists every cell of the isoform, so it cannot be grouped by cell.
sj_counts_per_cell <- function(summary) {
  cols <- c(Known_canonical = "Known_canonical_junctions",
            Known_Non_canonical = "Known_non_canonical_junctions",
            Novel_canonical = "Novel_canonical_junctions",
            Novel_Non_canonical = "Novel_non_canonical_junctions")
  if (!all(cols %in% colnames(summary))) return(NULL)
  data.frame(CB = summary$CB, lapply(cols, function(cn) as.numeric(summary[[cn]])),
             check.names = FALSE)
}

# A cell without junctions has no share to report, so it is left out.
sj_props_per_cell <- function(summary) {
  counts <- sj_counts_per_cell(summary)
  if (is.null(counts)) return(NULL)
  total <- rowSums(counts[, -1, drop = FALSE])
  props <- counts
  props[, -1] <- counts[, -1] / total * 100
  props$total <- total
  props[total > 0, , drop = FALSE]
}

format_table_numbers <- function(df) {
  df[] <- lapply(df, function(x) if (is.numeric(x)) {
    trimws(formatC(x, format = "f", digits = 3, big.mark = ",", drop0trailing = TRUE))
  } else x)
  df
}

# Above this the data would collide with the inset, which is anchored at y = 45 in the
# main panel's coordinates — raise the two together or not at all.
ZOOM_INSET_MAX_PCT <- 25

# Window for the zoom inset's y axis. A degenerate range (every cell on the same value)
# would collapse the panel, so it is widened rather than passed through.
zoom_inset_limits <- function(max_val, min_val) {
  if (!is.finite(max_val) || !is.finite(min_val)) return(c(0, 100))
  if (max_val <= min_val) {
    pad <- max(abs(max_val) * 0.05, 0.01)
    return(c(min_val - pad, max_val + pad))
  }
  c(min_val, max_val)
}

# Same placeholder as the UMAP panes draw for a pane with nothing to show. Every pane is shown at
# page width, so the text is scaled by the chunk's fig.width to match the 8-in UMAP panes.
no_data_plot <- function() {
  fig_width <- knitr::opts_current$get("fig.width")
  if (is.null(fig_width)) fig_width <- 8
  ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0.5, y = 0.5, label = "No data available",
                      size = ggplot2::GeomText$default_aes$size * fig_width / 8) +
    ggplot2::theme_void()
}

# Helper: generic violin + box + mean-cross plot with shared theme
build_violin_plot <- function(df_long,
                              title,
                              x_labels,
                              fill_map,
                              color_map = fill_map,
                              x_title = "",
                              y_label = paste(count_label_plural, ", %", sep = ""),
                              legend = FALSE,
                              ylim = NULL,
                              override_outline_vars = character(0),
                              violin_alpha = 0.7,
                              box_alpha = 0.6,
                              box_width = 0.05,
                              x_tickangle = 45,
                              violin_outline_fill = FALSE,
                              box_outline_default = "grey20",
                              adjust = 1,
                              log_scale = FALSE,
                              ...) {
  # Clamp values for percentage / count plots
  if (grepl("%", y_label)) {
    df_long$Value <- pmin(pmax(df_long$Value, 0), 100)
  } else if (grepl("count", y_label, ignore.case = TRUE)) {
    df_long$Value <- pmax(df_long$Value, 0)
  }

  # Percentage violins: fixed 0–100 y-axis so plots are comparable, especially between categories
  if (is.null(ylim) && !isTRUE(log_scale) && grepl("%", y_label)) {
    ylim <- c(0, 100)
  }

  if (isTRUE(log_scale)) {
    df_long <- df_long[is.finite(df_long$Value) & df_long$Value > 0, , drop = FALSE]
  }

  p <- ggplot(df_long, aes(x = Variable, y = Value)) +
    {
      if (isTRUE(violin_outline_fill)) {
        geom_violin(aes(fill = Variable, color = Variable), alpha = violin_alpha, scale = "width", show.legend = legend, adjust = adjust, trim = TRUE)
      } else {
        geom_violin(aes(fill = Variable), color = "black", alpha = violin_alpha, scale = "width", show.legend = legend, adjust = adjust, trim = TRUE)
      }
    } +
    scale_fill_manual(values = fill_map, labels = x_labels) +
    {
      if (isTRUE(violin_outline_fill)) scale_color_manual(values = fill_map, guide = "none") else NULL
    } +
    scale_x_discrete(labels = x_labels) +
    labs(title = title, x = x_title, y = y_label) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      axis.title = element_text(size = 18),
      axis.text.y = element_text(size = 16),
      axis.text.x = element_text(size = 16, angle = x_tickangle, hjust = ifelse(x_tickangle == 0, 0.5, 1)),
      legend.position = if (legend) "bottom" else "none"
    )

  # Add boxplots per variable with correct outline color (grey90 overrides)
  for (var in levels(df_long$Variable)) {
    var_df <- df_long[df_long$Variable == var, , drop = FALSE]
    box_col <- if (var %in% override_outline_vars) "grey90" else box_outline_default
    p <- p + geom_boxplot(
      data = var_df,
      aes(x = Variable, y = Value, fill = Variable),
      width = box_width, outlier.shape = NA, alpha = box_alpha, show.legend = FALSE, color = box_col, lwd = 0.3
    )
  }

  # Add mean markers on top (moved here to separate from violin layer and ensure it is on top of boxplots)
  # na.rm via fun.args, not the layer's own na.rm: without it mean() returns NA for
  # any variable holding a cell whose proportion is undefined, and the marker for
  # that violin silently does not draw.
  p <- p + stat_summary(fun = mean, fun.args = list(na.rm = TRUE), geom = "point", shape = 4, size = 1, color = "red", stroke = 1, show.legend = FALSE)

  if (!is.null(ylim)) {
    p <- p + coord_cartesian(ylim = ylim)
  }

  if (isTRUE(log_scale)) {
    p <- p + scale_y_log10(labels = scales::comma)
  }

  # Zoomed inset for % plots (HTML and PDF): embedded in top-right whitespace.
  # Its y axis spans the observed range — on 0-100 it was a scaled-down copy of the panel.
  if (!isTRUE(log_scale) && identical(ylim, c(0, 100))) {
    finite_vals <- df_long$Value[is.finite(df_long$Value)]
    max_val_p <- if (length(finite_vals) > 0) max(finite_vals) else 0
    min_val_p <- if (length(finite_vals) > 0) min(finite_vals) else 0
    if (max_val_p > 0 && max_val_p < ZOOM_INSET_MAX_PCT) {
      n_grps <- nlevels(df_long$Variable)
      if (n_grps == 0) n_grps <- length(unique(df_long$Variable))
      gp_inset <- ggplot(df_long, aes(x = Variable, y = Value, fill = Variable)) +
        geom_violin(alpha = violin_alpha, scale = "width", trim = TRUE,
                    adjust = adjust, linewidth = 0.2) +
        geom_boxplot(width = 0.08, outlier.shape = NA, alpha = 0.5,
                     colour = "grey30", lwd = 0.2, show.legend = FALSE) +
        stat_summary(fun = mean, fun.args = list(na.rm = TRUE), geom = "point", shape = 4, size = 1,
                     color = "red", stroke = 1, show.legend = FALSE) +
        scale_fill_manual(values = fill_map) +
        scale_y_continuous(
          breaks = scales::breaks_pretty(n = 4),
          expand = expansion(mult = c(0.05, 0.08))
        ) +
        coord_cartesian(ylim = zoom_inset_limits(max_val_p, min_val_p)) +
        theme_classic(base_size = 11) +
        theme(
          legend.position  = "none",
          axis.title       = element_blank(),
          axis.text.x      = element_blank(),
          axis.ticks.x     = element_blank(),
          axis.ticks.length = unit(2, "pt"),
          plot.margin      = margin(2, 3, 2, 2, "pt"),
          plot.background  = element_rect(fill = "white", colour = "grey60", linewidth = 0.4),
          panel.background = element_rect(fill = "white")
        )
      p <- p + annotation_custom(
        ggplotGrob(gp_inset),
        xmin = n_grps + 0.6 - n_grps * 0.5, xmax = n_grps + 0.6,
        ymin = 45,  ymax = 99
      )
    }
  }

  return(p)
}

# ----------------------------------------------------------------
# Helper: Build Continuous UMAP (for coloring by %)
# ----------------------------------------------------------------
build_continuous_umap <- function(data, color_col, title, color_base = "blue") {
  mix_color <- function(col, target, amount) {
    c_rgb <- col2rgb(col)
    t_rgb <- col2rgb(target)
    mix <- c_rgb * (1 - amount) + t_rgb * amount
    rgb(mix[1], mix[2], mix[3], maxColorValue = 255)
  }

  if (!all(c("UMAP_1", "UMAP_2") %in% colnames(data))) {
    return(NULL)
  }

  plot_data <- data[!is.na(data[[color_col]]), ]
  if (nrow(plot_data) == 0) {
    return(NULL)
  }

  dark_color <- mix_color(color_base, "black", 0.6)
  light_color <- mix_color(color_base, "white", 0.8)

  p <- ggplot(plot_data, aes(x = UMAP_1, y = UMAP_2, color = .data[[color_col]])) +
    geom_point(alpha = 0.6, size = 0.5) +
    scale_color_gradientn(
      colors = c(light_color, color_base, dark_color),
      limits = c(0, max(plot_data[[color_col]], na.rm = TRUE))
    ) +
    guides(color = guide_colorbar(barwidth = 2.5, barheight = 15)) +
    labs(title = title, x = "UMAP 1", y = "UMAP 2", color = paste0(count_label_plural, ", %")) +
    theme_classic() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      axis.title = element_text(size = 18),
      axis.text.x = element_text(size = 16),
      axis.text.y = element_text(size = 16),
      legend.position = "right",
      legend.text = element_text(size = 14),
      legend.title = element_text(size = 16, face = "bold"),
      legend.key.height = unit(3, "cm"),
      legend.key.width = unit(1, "cm")
    )
  return(p)
}

generate_sqantisc_plots <- function(SQANTI_cell_summary, Classification_file, Junctions, report_output, generate_pdf = TRUE) {
  # Helper function to mix colors
  mix_color <- function(col, target, amount) {
    c_rgb <- col2rgb(col)
    t_rgb <- col2rgb(target)
    mix <- c_rgb * (1 - amount) + t_rgb * amount
    rgb(mix[1], mix[2], mix[3], maxColorValue = 255)
  }

  # Generate UMAP plots by structural category if UMAP exists
  if (exists("gg_umap") && !is.null(gg_umap)) {
    tryCatch(
      {
        umap_data <- gg_umap$data

        # Merge with SQANTI_cell_summary
        # umap_data has 'Barcode', SQANTI_cell_summary has 'CB'
        merged_umap <- inner_join(umap_data, SQANTI_cell_summary, by = c("Barcode" = "CB"))

        if (nrow(merged_umap) > 0) {
          gg_umap_by_category <<- list()

          # Define categories and their colors
          cat_colors <- c(
            "FSM_prop" = "#6BAED6",
            "ISM_prop" = "#FC8D59",
            "NIC_prop" = "#78C679",
            "NNC_prop" = "#EE6A50",
            "Genic_Genomic_prop" = "#969696",
            "Antisense_prop" = "#66C2A4",
            "Fusion_prop" = "goldenrod1",
            "Intergenic_prop" = "darksalmon",
            "Genic_intron_prop" = "#41B6C4"
          )

          cat_labels <- c(
            "FSM_prop" = "FSM",
            "ISM_prop" = "ISM",
            "NIC_prop" = "NIC",
            "NNC_prop" = "NNC",
            "Genic_Genomic_prop" = "Genic Genomic",
            "Antisense_prop" = "Antisense",
            "Fusion_prop" = "Fusion",
            "Intergenic_prop" = "Intergenic",
            "Genic_intron_prop" = "Genic Intron"
          )

          # Per-category column prefix as written by cell_metrics.py's
          # `cat_to_tag`: "genic" is tagged `Genic`, not `Genic_Genomic`, and
          # `Genic_intron` keeps its lowercase "intron". Neither survives being
          # derived from the display label above, which is how the short-read
          # and TSS loops below each ended up silently skipping panes. One map,
          # used everywhere a per-category column name is needed, so the two
          # cannot drift apart again.
          cat_col_prefixes <- c(
            "FSM_prop" = "FSM",
            "ISM_prop" = "ISM",
            "NIC_prop" = "NIC",
            "NNC_prop" = "NNC",
            "Genic_Genomic_prop" = "Genic",
            "Antisense_prop" = "Antisense",
            "Fusion_prop" = "Fusion",
            "Intergenic_prop" = "Intergenic",
            "Genic_intron_prop" = "Genic_intron"
          )

          for (cat_col in names(cat_colors)) {
            if (cat_col %in% colnames(merged_umap)) {
              cat_color <- cat_colors[[cat_col]]
              cat_label <- cat_labels[[cat_col]]

              dark_color <- mix_color(cat_color, "black", 0.6)
              light_color <- mix_color(cat_color, "white", 0.8)

              p <- ggplot(merged_umap, aes(x = UMAP_1, y = UMAP_2, color = .data[[cat_col]])) +
                geom_point(alpha = 0.6, size = 0.5) +
                theme_classic() +
                labs(title = paste("UMAP - %", cat_label), x = "UMAP 1", y = "UMAP 2", color = paste0(count_label_plural, ", %")) +
                theme(
                  plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
                  axis.title = element_text(size = 18),
                  axis.text.x = element_text(size = 16),
                  axis.text.y = element_text(size = 16),
                  legend.text = element_text(size = 14),
                  legend.title = element_text(size = 16, face = "bold"),
                  legend.position = "right",
                  legend.key.height = unit(3, "cm"),
                  legend.key.width = unit(1, "cm") # Thicker legend bar
                ) +
                scale_color_gradientn(colors = c(light_color, cat_color, dark_color)) + # Custom gradient
                guides(color = guide_colorbar(barwidth = 2.5, barheight = 15)) # Make legend bar thicker and taller

              gg_umap_by_category[[cat_label]] <<- p
            }
          }

          # ----------------------------------------------------------------
          # Common Helpers for Cluster Violin Plots
          # ----------------------------------------------------------------
          prepare_violin_data <- function(data, y_col) {
            df <- data[!is.na(data[[y_col]]), c("Cluster", y_col)]
            colnames(df) <- c("Variable", "Value")
            df$Variable <- as.factor(df$Variable)
            return(df)
          }

          # prepare_violin_data() drops cells without a value, and ggplot cannot draw a violin
          # with no rows, so a column no cell has a value for gets no plot.
          has_values <- function(col) col %in% colnames(merged_umap) && any(!is.na(merged_umap[[col]]))

          unique_clusters <- levels(merged_umap$Cluster)
          cluster_colors <- scales::hue_pal()(length(unique_clusters))
          names(cluster_colors) <- unique_clusters

          # ----------------------------------------------------------------
          # Structural Categories Support by Cluster (Violin Plots)
          # ----------------------------------------------------------------
          gg_cat_cluster_plots <<- list()
          for (cat_col in names(cat_colors)) {
            if (has_values(cat_col)) {
              cat_color <- cat_colors[[cat_col]]
              cat_label <- cat_labels[[cat_col]]

              fixed_color_map <- rep(cat_color, length(unique_clusters))
              names(fixed_color_map) <- unique_clusters

              cat_data <- prepare_violin_data(merged_umap, cat_col)

              gg_cat_cluster_plots[[cat_label]] <<- build_violin_plot(
                df_long = cat_data,
                title = paste(cat_label, "Distribution"),
                x_labels = levels(cat_data$Variable),
                fill_map = fixed_color_map,
                y_label = paste(count_label_plural, ", %", sep = ""),
                legend = FALSE,
                x_title = "Cluster",
                x_tickangle = 0,
                ylim = c(0, 100),
                violin_outline_fill = TRUE,
                violin_alpha = 0.7,
                box_alpha = 0.3
              )
            }
          }

          # ----------------------------------------------------------------
          # Length Distribution by Cluster (Violin/Box Plots)
          # ----------------------------------------------------------------
          tryCatch({
            cb_cluster_map <- umap_data[, c("Barcode", "Cluster"), drop = FALSE]
            cb_cluster_map <- cb_cluster_map[!is.na(cb_cluster_map$Barcode) & cb_cluster_map$Barcode != "", , drop = FALSE]

            # Weighted quantile (type-7-like, via cumulative-weight interpolation) and a
            # weighted five-number box summary. Used so the FL weight of each transcript
            # drives the box/whiskers exactly as replicating rows would, without
            # materialising per-read rows.
            wtd_quantile <- function(x, w, probs) {
              ok <- is.finite(x) & is.finite(w) & w > 0
              x <- x[ok]; w <- w[ok]
              if (length(x) == 0) return(rep(NA_real_, length(probs)))
              if (length(x) == 1) return(rep(x, length(probs)))
              o <- order(x); x <- x[o]; w <- w[o]
              cw <- cumsum(w)
              p <- (cw - 0.5 * w) / sum(w)
              # approx needs >=2 distinct x-coords; degenerate weights collapse to the median
              if (length(unique(p)) < 2) return(rep(stats::median(x), length(probs)))
              stats::approx(p, x, xout = probs, rule = 2, ties = "ordered")$y
            }
            wtd_box_stats <- function(x, w) {
              q <- wtd_quantile(x, w, c(0.25, 0.5, 0.75))
              if (any(is.na(q))) return(data.frame(ymin = NA_real_, lower = NA_real_,
                                                   middle = NA_real_, upper = NA_real_, ymax = NA_real_))
              iqr <- q[3] - q[1]
              ok <- is.finite(x) & is.finite(w) & w > 0
              xin <- x[ok][x[ok] >= q[1] - 1.5 * iqr & x[ok] <= q[3] + 1.5 * iqr]
              data.frame(ymin = min(xin), lower = q[1], middle = q[2], upper = q[3], ymax = max(xin))
            }

            cls_for_len <- Classification_file
            cls_for_len$length_num <- suppressWarnings(as.numeric(cls_for_len$length))
            # Narrow to just the columns the plot needs BEFORE exploding, so the
            # per-(transcript, cell) frame stays small (a few numeric/factor columns).
            .len_keep <- intersect(c("isoform", "length_num", "structural_category", "CB", "FL"),
                                   colnames(cls_for_len))
            cls_for_len <- cls_for_len[, .len_keep, drop = FALSE]

            if (mode == "isoforms" && "FL" %in% colnames(cls_for_len) && "CB" %in% colnames(cls_for_len)) {
              cls_for_len$CB_raw <- as.character(cls_for_len$CB)
              cls_for_len$FL_raw <- as.character(cls_for_len$FL)
              cls_for_len <- tidyr::separate_rows(cls_for_len, CB_raw, FL_raw, sep = ",")
              cls_for_len$FL_num   <- suppressWarnings(as.numeric(trimws(cls_for_len$FL_raw)))
              cls_for_len$FL_num[is.na(cls_for_len$FL_num) | cls_for_len$FL_num < 1] <- 1
              cls_for_len$CB_clean <- trimws(cls_for_len$CB_raw)
            } else if ("CB" %in% colnames(cls_for_len)) {
              cls_for_len$CB_clean <- as.character(cls_for_len$CB)
              cls_for_len$FL_num   <- 1
            } else {
              cls_for_len <- data.frame()
            }

            if (nrow(cls_for_len) > 0) {
              cls_for_len <- merge(cls_for_len, cb_cluster_map,
                                   by.x = "CB_clean", by.y = "Barcode", all.x = FALSE)
              cls_for_len <- cls_for_len[
                !is.na(cls_for_len$length_num) & cls_for_len$length_num > 0 &
                !is.na(cls_for_len$Cluster), , drop = FALSE]

              # Collapse to per-(transcript, cluster) with weight = sum(FL). This replaces
              # the old rep(FL) row replication: a weighted violin/box over these rows is
              # identical to one over the FL-replicated reads, at a fraction of the rows.
              if (nrow(cls_for_len) > 0 && "isoform" %in% colnames(cls_for_len)) {
                cls_for_len <- cls_for_len %>%
                  dplyr::group_by(isoform, Cluster, structural_category) %>%
                  dplyr::summarise(length_num = dplyr::first(length_num),
                                   w = sum(FL_num), .groups = "drop") %>%
                  as.data.frame()
              } else {
                cls_for_len$w <- cls_for_len$FL_num
              }

              build_len_cluster_plot <- function(df_sub, title_str, colors = cluster_colors) {
                if (nrow(df_sub) == 0) return(NULL)
                df_sub$Cluster <- factor(df_sub$Cluster, levels = unique_clusters)
                box_df <- df_sub %>%
                  dplyr::group_by(Cluster) %>%
                  dplyr::group_modify(~ wtd_box_stats(.x$length_num, .x$w)) %>%
                  dplyr::ungroup() %>%
                  as.data.frame()
                box_df <- box_df[!is.na(box_df$middle), , drop = FALSE]
                mean_df <- df_sub %>%
                  dplyr::group_by(Cluster) %>%
                  dplyr::summarise(m = stats::weighted.mean(length_num, w), .groups = "drop") %>%
                  as.data.frame()
                ggplot(df_sub, aes(x = Cluster, y = length_num, fill = Cluster)) +
                  geom_violin(aes(color = Cluster, weight = w), alpha = 0.7, scale = "width",
                              adjust = 1, trim = TRUE, show.legend = FALSE) +
                  scale_color_manual(values = colors, guide = "none") +
                  geom_boxplot(data = box_df,
                               aes(x = Cluster, ymin = ymin, lower = lower, middle = middle,
                                   upper = upper, ymax = ymax, fill = Cluster),
                               stat = "identity", width = 0.05, alpha = 0.5,
                               color = "grey20", inherit.aes = FALSE, show.legend = FALSE) +
                  geom_point(data = mean_df, aes(x = Cluster, y = m), shape = 4,
                             size = 1, color = "red", stroke = 1, inherit.aes = FALSE,
                             show.legend = FALSE) +
                  scale_fill_manual(values = colors) +
                  scale_y_log10(labels = scales::comma) +
                  labs(
                    title = title_str,
                    x     = "Cluster",
                    y     = "Length, bp"
                  ) +
                  theme_classic(base_size = 11) +
                  theme(
                    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
                    axis.title = element_text(size = 18),
                    axis.text.y = element_text(size = 16),
                    axis.text.x = element_text(size = 16),
                    legend.position = "none"
                  )
              }

              all_label <- all_entities_label
              gg_len_cluster_plots <<- list()
              gg_len_cluster_plots[[all_label]] <<- build_len_cluster_plot(
                cls_for_len, paste(all_label, "Length Distribution by Cluster")
              )

              cat_sc_map <- c(
                "FSM"           = "full-splice_match",
                "ISM"           = "incomplete-splice_match",
                "NIC"           = "novel_in_catalog",
                "NNC"           = "novel_not_in_catalog",
                "Genic Genomic" = "genic",
                "Antisense"     = "antisense",
                "Fusion"        = "fusion",
                "Intergenic"    = "intergenic",
                "Genic Intron"  = "genic_intron"
              )
              for (lbl in names(cat_sc_map)) {
                # Find the matching cat_colors key (e.g. "FSM_prop" for lbl "FSM")
                cat_col_key <- names(cat_colors)[match(lbl, cat_labels)]
                cat_hex <- if (!is.na(cat_col_key) && cat_col_key %in% names(cat_colors))
                  cat_colors[[cat_col_key]] else "#888888"
                fixed_cat_colors <- rep(cat_hex, length(unique_clusters))
                names(fixed_cat_colors) <- unique_clusters

                sub_df <- cls_for_len[
                  !is.na(cls_for_len$structural_category) &
                    cls_for_len$structural_category == cat_sc_map[[lbl]], , drop = FALSE]
                if (nrow(sub_df) > 0) {
                  gg_len_cluster_plots[[lbl]] <<- build_len_cluster_plot(
                    sub_df, paste(lbl, "Length Distribution by Cluster"),
                    colors = fixed_cat_colors
                  )
                }
              }
            }
          }, error = function(e) {
            message("Could not build length-by-cluster plots: ", e$message)
          })

          # ----------------------------------------------------------------
          # Short Read Support by Cluster (Violin Plots)
          # ----------------------------------------------------------------
          # Use the new column name: srjunctions_support_prop
          if ("srjunctions_support_prop" %in% colnames(merged_umap) && sum(merged_umap$srjunctions_support_prop, na.rm = TRUE) > 0) {
            gg_sr_cluster_plots <<- list()

            # ----------------------------------------------------------------
            # TSS Ratio Validated Support by Cluster (Violin Plots)
            # ----------------------------------------------------------------
            if ("TSS_ratio_validated_prop" %in% colnames(merged_umap) && sum(merged_umap$TSS_ratio_validated_prop, na.rm = TRUE) > 0) {
              gg_tss_cluster_plots <<- list()

              # 1. Pooled plot - TSS
              # Use Cluster Colors (same as Junctions Coverage)
              p_all_tss <- build_violin_plot(
                df_long = prepare_violin_data(merged_umap, "TSS_ratio_validated_prop"),
                title = paste(all_counts_label, "TSS Validation by Short Reads"),
                x_labels = levels(merged_umap$Cluster),
                fill_map = cluster_colors,
                x_title = "Cluster",
                y_label = paste0(count_label_plural, " Validated, %"),
                x_tickangle = 0,
                violin_outline_fill = TRUE,
                violin_alpha = 0.7,
                box_alpha = 0.3
              )
              gg_tss_cluster_plots[[all_counts_label]] <<- p_all_tss

              # 2. Per-Category Plots - TSS
              # Use Category Color for ALL clusters
              for (cat_col in names(cat_colors)) {
                tag <- cat_labels[[cat_col]]
                prop_col <- paste0(cat_col_prefixes[[cat_col]], "_TSS_ratio_validated_prop")

                if (has_values(prop_col)) {
                  # Define single color map
                  current_cat_color <- cat_colors[[cat_col]]
                  fixed_color_map <- rep(current_cat_color, length(unique_clusters))
                  names(fixed_color_map) <- unique_clusters

                  p_cat_tss <- build_violin_plot(
                    df_long = prepare_violin_data(merged_umap, prop_col),
                    title = paste(tag, "TSS Validation by Short Reads"),
                    x_labels = levels(merged_umap$Cluster),
                    fill_map = fixed_color_map,
                    x_title = "Cluster",
                    y_label = paste0(count_label_plural, " Validated, %"),
                    x_tickangle = 0,
                    violin_outline_fill = TRUE,
                    violin_alpha = 0.7,
                    box_alpha = 0.3
                  )
                  gg_tss_cluster_plots[[tag]] <<- p_cat_tss
                }
              }
            }

            # ----------------------------------------------------------------
            # Short Read Support by Cluster (Violin Plots)
            # ----------------------------------------------------------------
            # 1. Global Plot
            global_data <- prepare_violin_data(merged_umap, "srjunctions_support_prop")

            # Use build_violin_plot (which returns a ggplot object)
            gg_sr_cluster_plots[[all_counts_label]] <<- build_violin_plot(
              df_long = global_data,
              title = paste(all_counts_label, "Junction Coverage by Short Reads"),
              x_labels = levels(global_data$Variable),
              fill_map = cluster_colors,
              y_label = paste0(count_label_plural, " Supported, %"),
              legend = FALSE,
              x_title = "Cluster",
              x_tickangle = 0,
              ylim = c(0, 100),
              violin_outline_fill = TRUE,
              violin_alpha = 0.7,
              box_alpha = 0.3
            )

            # 2. Per-Category Plots
            # For these, we want to maintain the specific Structural Category color Scheme?
            # The user said: "the colors used for the violins and boxes should be the same in each structural category and the color should be the corresponding to the structural category."
            # This implies that for the FSM plot, ALL clusters should be colored with the FSM color.

            for (cat_col in names(cat_labels)) {
              # cat_labels[[cat_col]] is e.g. "FSM", "Genic Genomic"
              tag <- cat_labels[[cat_col]]
              # New column name format: {PREFIX}_srjunctions_support_prop
              sr_col <- paste0(cat_col_prefixes[[cat_col]], "_srjunctions_support_prop")

              if (has_values(sr_col)) {
                cat_data <- prepare_violin_data(merged_umap, sr_col)

                current_cat_color <- cat_colors[[cat_col]]
                fixed_color_map <- rep(current_cat_color, length(unique_clusters))
                names(fixed_color_map) <- unique_clusters

                title <- paste(tag, "Junction Coverage by Short Reads")

                gg_sr_cluster_plots[[tag]] <<- build_violin_plot(
                  df_long = cat_data,
                  title = title,
                  x_labels = levels(cat_data$Variable),
                  fill_map = fixed_color_map, # Per-category uses the category color for all clusters
                  y_label = paste0(count_label_plural, " Supported, %"),
                  legend = FALSE,
                  x_title = "Cluster",
                  x_tickangle = 0,
                  ylim = c(0, 100),
                  violin_outline_fill = TRUE,
                  violin_alpha = 0.7,
                  box_alpha = 0.3
                )
              }
            }
          }
        }
      },
      error = function(e) {
        print(paste("Error generating UMAP by category plots:", e$message))
      }
    )
  }

  # ----------------------------------------------------------------
  # Short Read (SJ) Validation UMAPs
  # ----------------------------------------------------------------
  gg_sr_umap_plots <<- list()
  # All-NA means the run never measured short-read support, so there is nothing to
  # colour the UMAP by. Column presence alone used to imply a 0-filled column.
  if (exists("merged_umap") && "srjunctions_support_prop" %in% colnames(merged_umap) &&
      any(!is.na(merged_umap$srjunctions_support_prop))) {
    # Global
    gg_sr_umap_plots[[all_counts_label]] <<- build_continuous_umap(
      merged_umap,
      "srjunctions_support_prop",
      paste(all_counts_label, "Junction Coverage by Short Reads"),
      color_base = "#cd4f39"
    )

    # Per-Category
    for (cat_col in names(cat_labels)) {
      tag <- cat_labels[[cat_col]]
      sr_col <- paste0(cat_col_prefixes[[cat_col]], "_srjunctions_support_prop")

      if (sr_col %in% colnames(merged_umap) && any(!is.na(merged_umap[[sr_col]]))) {
        gg_sr_umap_plots[[tag]] <<- build_continuous_umap(
          merged_umap,
          sr_col,
          paste(tag, "Junction Coverage by Short Reads"),
          color_base = cat_colors[[cat_col]]
        )
      }
    }
  }

  # ----------------------------------------------------------------
  # TSS Validation UMAPs
  # ----------------------------------------------------------------
  gg_tss_umap_plots <<- list()
  if (exists("merged_umap") && "TSS_ratio_validated_prop" %in% colnames(merged_umap) &&
      any(!is.na(merged_umap$TSS_ratio_validated_prop))) {
    # Global
    gg_tss_umap_plots[[all_counts_label]] <<- build_continuous_umap(
      merged_umap,
      "TSS_ratio_validated_prop",
      paste(all_counts_label, "TSS Validation by Short Reads"),
      color_base = "#ffc125"
    )

    # Per-Category
    for (cat_col in names(cat_labels)) {
      tag <- cat_labels[[cat_col]]
      tss_col <- paste0(cat_col_prefixes[[cat_col]], "_TSS_ratio_validated_prop")

      if (tss_col %in% colnames(merged_umap) && any(!is.na(merged_umap[[tss_col]]))) {
        gg_tss_umap_plots[[tag]] <<- build_continuous_umap(
          merged_umap,
          tss_col,
          paste(tag, "TSS Validation by Short Reads"),
          color_base = cat_colors[[cat_col]]
        )
      }
    }
  }

  # Helper: grouped violins by bin with legend (Annotated/Novel) using ggplot, rebuildable for PDF
  # df must contain columns: bin, group, value
  build_grouped_violin_plot <- function(df,
                                        bin_levels,
                                        group_levels,
                                        title,
                                        fill_map,
                                        legend_labels,
                                        y_label = "Genes, %",
                                        ylim = c(0, 100),
                                        violin_alpha = 0.5,
                                        box_alpha = 0.3,
                                        box_width = 0.05,
                                        x_tickangle = 45,
                                        dodge_width = 0.8) {
    # Ensure factors
    df$bin <- factor(df$bin, levels = bin_levels)
    df$group <- factor(df$group, levels = group_levels)

    # Clamp values to ylim range
    df$value <- pmin(pmax(df$value, ylim[1]), ylim[2])

    p <- ggplot(df, aes(x = bin, y = value, fill = group)) +
      geom_violin(aes(color = group),
        alpha = violin_alpha,
        position = position_dodge(width = dodge_width),
        scale = "width",
        trim = TRUE,
        adjust = 1,
        linewidth = 0.3,
        show.legend = TRUE
      ) +
      geom_boxplot(aes(group = interaction(bin, group)),
        width = box_width,
        outlier.shape = NA,
        fill = NA,
        color = "grey20",
        alpha = box_alpha,
        position = position_dodge(width = dodge_width),
        show.legend = FALSE
      ) +
      stat_summary(aes(group = group),
        fun = mean, fun.args = list(na.rm = TRUE), geom = "point", shape = 4, size = 1,
        colour = "red", stroke = 0.9,
        position = position_dodge(width = dodge_width),
        show.legend = FALSE
      ) +
      # name = NULL, not just a blank legend.title: the PDF theme's element_text replaces the blank.
      scale_fill_manual(values = fill_map, labels = legend_labels, name = NULL) +
      scale_color_manual(values = fill_map, guide = "none") +
      labs(title = title, x = "", y = y_label) +
      theme_classic(base_size = 11) +
      theme(
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
        axis.title = element_text(size = 18),
        axis.text.y = element_text(size = 16),
        axis.text.x = element_text(size = 16, 
          angle = if (!is.null(x_tickangle) && x_tickangle != 0) x_tickangle else 0,
          hjust = ifelse(!is.null(x_tickangle) && x_tickangle == 0, 0.5, 1)
        ),
        legend.position = "bottom",
        legend.text = element_text(size = 14),
        legend.title = element_blank()
      )

    if (!is.null(ylim)) {
      p <- p + coord_cartesian(ylim = ylim)
    }
    return(p)
  }
  `%||%` <- function(x, y) if (is.null(x)) y else x
  assign_plot <- function(name, plot) assign(name, plot, envir = .GlobalEnv)
  build_violin_from_long <- function(df_long, args) {
    do.call(build_violin_plot, c(list(df_long = df_long), args))
  }
  single_violin <- function(df, cfg) {
    var <- cfg$column
    df_long <- data.frame(Variable = factor(var, levels = var), Value = df[[var]])
    fill_map <- setNames(cfg$fill, var)
    base_args <- list(
      title = cfg$title,
      x_labels = cfg$x_labels %||% cfg$x_label,
      fill_map = fill_map,
      legend = cfg$legend %||% FALSE
    )
    if (!is.null(cfg$y_label)) base_args$y_label <- cfg$y_label
    plot_args <- c(base_args, cfg$plot_args %||% list())
    assign_plot(cfg$name, build_violin_from_long(df_long, plot_args))
  }
  pivot_violin <- function(df, cfg) {
    df_long <- pivot_long(df, cfg$columns)
    fill_map <- cfg$fill_map %||% setNames(rep(cfg$fill, length(cfg$columns)), cfg$columns)
    base_args <- list(
      title = cfg$title,
      x_labels = cfg$x_labels,
      fill_map = fill_map,
      legend = cfg$legend %||% FALSE
    )
    if (!is.null(cfg$y_label)) base_args$y_label <- cfg$y_label
    plot_args <- c(base_args, cfg$plot_args %||% list())
    assign_plot(cfg$name, build_violin_from_long(df_long, plot_args))
  }
  theme_pdf_paper <- theme(
    plot.title = element_text(size = 24, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 20),
    axis.text = element_text(size = 16),
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 16),
    legend.text = element_text(size = 16),
    legend.title = element_text(size = 20, face = "bold")
  )

  # Helper: apply PDF paper theme + auto-wrap long titles
  apply_pdf_theme <- function(p) {
    if (inherits(p, "gg")) {
      ttl <- p$labels$title
      if (!is.null(ttl) && nchar(ttl) > 55) {
        p <- p + labs(title = stringr::str_wrap(ttl, width = 55))
      }
      p <- p + theme_pdf_paper
    }
    p
  }

  render_pdf_plot <- function(name) {
    if (exists(name)) {
      p <- get(name)
      p <- apply_pdf_theme(p)
      if (inherits(p, "gg")) print(p) else print(p)
    }
  }

  render_pdf_plot_centered <- function(name, width_frac = 0.45) {
    if (!exists(name)) {
      return(invisible(NULL))
    }
    p <- get(name)
    p <- apply_pdf_theme(p)
    g <- if (inherits(p, "grob")) p else ggplotGrob(p)
    left_right <- (1 - width_frac) / 2
    grid.arrange(nullGrob(), g, nullGrob(), widths = c(left_right, width_frac, left_right), newpage = TRUE)
  }

  # Helper: build length-distribution violins for given column prefix
  # If mono=TRUE, uses *_length_mono_prop columns; otherwise *_length_prop
  build_len_violin_for_prefix <- function(df, prefix, title, fill_color, box_fill = NULL, mono = FALSE, box_outline_color = "grey20", violin_alpha = 0.5, box_alpha = 0.3, violin_outline_fill = FALSE, format = "ggplot") {
    suffix <- if (mono) "_length_mono_prop" else "_length_prop"
    cols <- paste0(prefix, c("_250b", "_500b", "_short", "_mid", "_long"), suffix)
    cols <- cols[cols %in% colnames(df)]
    if (length(cols) == 0) {
      return(NULL)
    }

    df_long <- pivot_long(df, cols)
    fill_map <- setNames(rep(fill_color, length(cols)), cols)
    color_map <- setNames(rep(fill_color, length(cols)), cols)
    x_labels <- c("0-250bp", "250-500bp", "500-1000bp", "1000-2000bp", ">2000bp")
    names(x_labels) <- cols

    build_violin_plot(
      df_long = df_long,
      title = title,
      x_labels = x_labels,
      fill_map = fill_map,
      color_map = color_map,
      y_label = paste(count_label_plural, ", %", sep = ""),
      legend = FALSE,
      violin_alpha = violin_alpha,
      box_alpha = box_alpha,
      box_width = 0.05,
      x_tickangle = 45,
      violin_outline_fill = violin_outline_fill,
      box_outline_default = box_outline_color
    )
  }

  # Meta-transcript body coverage profile plot
  # Shows where reads cover their reference transcripts (0%=5' to 100%=3'),
  # one line per reference transcript length bin.
  build_meta_coverage_plot <- function(cls_df, n_bins = 100) {
    required_cols <- c("diff_to_TSS", "diff_to_TTS", "ref_length", "length")
    if (!all(required_cols %in% colnames(cls_df))) {
      return(NULL)
    }

    keep_cols <- c(
      required_cols,
      if ("count" %in% colnames(cls_df)) "count"
    )
    df <- cls_df[, keep_cols, drop = FALSE]
    for (col in required_cols) df[[col]] <- suppressWarnings(as.numeric(df[[col]]))
    if (!("count" %in% colnames(df))) df$count <- 1L
    df$count <- suppressWarnings(as.numeric(df$count))
    df$count[is.na(df$count) | df$count <= 0] <- 1
    df <- df[complete.cases(df[, required_cols]) & df$ref_length > 0, ]
    if (nrow(df) == 0) {
      return(NULL)
    }

    # Compute coverage fractions (fraction of ref body covered by each read).
    # diff_to_TSS/diff_to_TTS are now transcript-level (spliced) distances from
    # SQANTI3, so the same formula applies to both FSM and ISM:
    #   start_frac = -diff_to_TSS / ref_length   (positive diff = upstream overshoot)
    #   end_frac   = 1 + diff_to_TTS / ref_length (negative diff = early termination)
    df$start_frac <- pmax(0, pmin(1, -df$diff_to_TSS / df$ref_length))
    df$end_frac   <- pmax(0, pmin(1, 1 + df$diff_to_TTS / df$ref_length))

    # Safety: keep only rows where end > start
    df <- df[df$end_frac > df$start_frac, ]
    if (nrow(df) == 0) {
      return(NULL)
    }

    # Bin by reference transcript length
    df$len_bin <- cut(df$ref_length,
      breaks = c(0, 250, 500, 1000, 2000, 5000, Inf),
      labels = c("0-250bp", "250-500bp", "500bp-1kb", "1-2kb", "2-5kb", ">5kb"),
      right = FALSE
    )

    # For each bin, compute weighted % of reads covering each position
    bin_positions <- seq(0, 1, length.out = n_bins + 1)
    bin_mids <- (bin_positions[-length(bin_positions)] + bin_positions[-1]) / 2

    profile_list <- lapply(levels(df$len_bin), function(lb) {
      sub <- df[df$len_bin == lb, ]
      if (nrow(sub) == 0) {
        return(NULL)
      }
      total_weight <- sum(sub$count)
      coverage <- vapply(seq_len(n_bins), function(i) {
        pos <- bin_mids[i]
        sum(sub$count[sub$start_frac <= pos & sub$end_frac >= pos]) / total_weight * 100
      }, numeric(1))
      data.frame(
        position = bin_mids * 100,
        coverage = coverage,
        len_bin = lb,
        n_reads = total_weight,
        stringsAsFactors = FALSE
      )
    })
    profile_df <- do.call(rbind, Filter(Negate(is.null), profile_list))
    if (is.null(profile_df) || nrow(profile_df) == 0) {
      return(NULL)
    }

    profile_df$len_bin <- factor(profile_df$len_bin, levels = levels(df$len_bin))

    # RColorConesa main palette (7 discrete base colors)
    n_levels <- nlevels(df$len_bin)
    bin_colors <- c("#00B0A5", "#E1744E", "#FAC24A", "#6DC8E5", "#E7A5CB", "#9C8AB4", "#E44067")[seq_len(n_levels)]

    p <- ggplot(profile_df, aes(x = position, y = coverage, color = len_bin)) +
      geom_line(linewidth = 0.9, alpha = 0.85) +
      scale_color_manual(values = setNames(bin_colors, levels(profile_df$len_bin))) +
      scale_x_continuous(breaks = seq(0, 100, by = 10), limits = c(0, 100)) +
      scale_y_continuous(limits = c(0, 100)) +
      labs(
        title = paste(entity_label, "Body Coverage Along Reference Transcript"),
        x = "Position along reference transcript (%)\n5' -> 3'",
        y = paste(count_label_plural, "covering position, %"),
        color = "Reference length"
      ) +
      theme_classic(base_size = 14) +
      theme(
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
        axis.title = element_text(size = 18),
        axis.text = element_text(size = 16),
        legend.position = "bottom",
        legend.title = element_text(face = "bold", size = 16),
        legend.text = element_text(size = 14)
      ) +
      guides(color = guide_legend(nrow = 2, byrow = TRUE))
    return(p)
  }

  # Build GTF reference length violin/boxplot comparison (works for both 'isoforms' and 'reads' modes)
  build_ref_vs_sample_lengths <- function(cls_df, ref_gtf, mode = "isoforms") {
    if (is.null(ref_gtf)) {
      return(NULL)
    }

    # Strip quotes if passed by the shell
    ref_gtf <- gsub('^"|"$', "", ref_gtf)

    if (!file.exists(ref_gtf)) {
      return(NULL)
    }

    # 1. Sample Transcripts
    if (!"length" %in% colnames(cls_df)) {
      return(NULL)
    }
    sample_lengths <- suppressWarnings(as.numeric(cls_df$length))
    sample_lengths <- sample_lengths[!is.na(sample_lengths) & sample_lengths > 0]

    if (length(sample_lengths) == 0) {
      return(NULL)
    }

    sample_label <- if (mode == "isoforms") "Sample Isoforms" else "Sample Reads"
    sample_df <- data.frame(
      length = sample_lengths,
      Dataset = sample_label,
      stringsAsFactors = FALSE
    )

    # 2. Reference Transcripts via data.table rapid GTF parsing
    # Skip comment lines explicitly to prevent fread from guessing incorrect column number
    skip_lines <- 0
    con <- try(file(ref_gtf, "r"), silent = TRUE)
    if (!inherits(con, "try-error")) {
      while (TRUE) {
        line <- suppressWarnings(readLines(con, n = 1))
        if (length(line) == 0) break
        if (startsWith(line, "#")) {
          skip_lines <- skip_lines + 1
        } else {
          break
        }
      }
      close(con)
    }

    gtf <- tryCatch(
      data.table::fread(ref_gtf, sep = "\t", skip = skip_lines, header = FALSE, fill = TRUE, quote = ""),
      error = function(e) NULL
    )
    if (is.null(gtf) || nrow(gtf) == 0 || ncol(gtf) < 9) {
      return(NULL)
    }

    # V3 = feature, V4 = start, V5 = end, V9 = attributes
    exons <- gtf[V3 == "exon"]
    if (nrow(exons) == 0) {
      return(NULL)
    }

    exons[, start_pos := suppressWarnings(as.numeric(V4))]
    exons[, end_pos := suppressWarnings(as.numeric(V5))]
    exons <- exons[!is.na(start_pos) & !is.na(end_pos)]
    exons[, exon_length := end_pos - start_pos + 1]

    # Extract transcript_id via regex
    exons[, transcript_id := sub(".*transcript_id \"([^\"]+)\".*", "\\1", V9)]

    # Aggregate by transcript
    ref_lengths_dt <- exons[, .(length = sum(exon_length, na.rm = TRUE)), by = transcript_id]
    ref_lengths <- ref_lengths_dt$length[ref_lengths_dt$length > 0]

    if (length(ref_lengths) == 0) {
      return(NULL)
    }

    ref_df <- data.frame(
      length = ref_lengths,
      Dataset = "Reference Transcriptome",
      stringsAsFactors = FALSE
    )

    # 3. Combine and Plot
    plot_df <- rbind(sample_df, ref_df)
    dataset_levels <- c("Reference Transcriptome", sample_label)
    plot_df$Dataset <- factor(plot_df$Dataset, levels = dataset_levels)
    pal <- setNames(c("#1fa291", "#f5c05d"), dataset_levels)
    y_axis_label <- "Length, bp"
    plot_subtitle <- if (mode == "isoforms") "Reference transcriptome vs. Sample isoforms" else "Reference transcriptome vs. Sample reads"

    p <- ggplot(plot_df, aes(x = Dataset, y = length, fill = Dataset)) +
      geom_violin(aes(color = Dataset), alpha = 0.7, scale = "width", adjust = 1, trim = TRUE, show.legend = FALSE) +
      scale_color_manual(values = pal, guide = "none") +
      geom_boxplot(width = 0.05, alpha = 0.6, outlier.shape = NA, color = "grey20", show.legend = FALSE) +
      stat_summary(fun = mean, fun.args = list(na.rm = TRUE), geom = "point", shape = 4, size = 1, color = "red", stroke = 1, show.legend = FALSE) +
      scale_y_log10(labels = scales::comma) +
      scale_fill_manual(values = pal) +
      labs(
        title = paste0("Transcript Length Distribution:\n", plot_subtitle),
        x = "",
        y = y_axis_label
      ) +
      theme_classic(base_size = 11) +
      theme(
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
        axis.title = element_text(size = 18),
        axis.text.y = element_text(size = 16),
        axis.text.x = element_text(size = 16, angle = 45, hjust = 1)
      )

    return(p)
  }

  # Helper: build a per-category exon count profile (median + IQR across cells)
  build_exon_profile_plot <- function(df_prof, title, line_color, k_max = 20, y_label = paste(count_label_plural, ", %", sep = ""), n_cells = NULL) {
    # Sanitize title
    title <- tryCatch(
      {
        t <- as.character(title)
        trimws(gsub("\n.*", "", t))
      },
      error = function(e) "Exon Profile"
    )

    # Canonical Fusion color override
    FUSION_COLOR <- "#F1C40F"
    detect_fusion <- function(df) {
      tryCatch(
        {
          ttl_has <- grepl("Fusion", title, ignore.case = TRUE)
          in_df <- "category" %in% colnames(df) && any(grepl("Fusion", df$category, ignore.case = TRUE))
          ttl_has || in_df
        },
        error = function(e) FALSE
      )
    }
    if (detect_fusion(df_prof)) {
      line_color <- FUSION_COLOR
    }

    # Helpers: color utilities
    lighten_hex <- function(hex, amount = 0.35) {
      rgb <- grDevices::col2rgb(hex)
      r <- as.integer(round(rgb[1] + (255 - rgb[1]) * amount))
      g <- as.integer(round(rgb[2] + (255 - rgb[2]) * amount))
      b <- as.integer(round(rgb[3] + (255 - rgb[3]) * amount))
      grDevices::rgb(r, g, b, maxColorValue = 255)
    }

    if (is.null(df_prof) || nrow(df_prof) == 0 || all(!is.finite(df_prof$median))) {
      p_empty <- ggplot() +
        labs(title = title, subtitle = "No data available for this category") +
        theme_minimal(base_size = 14) +
        theme(
          plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
          plot.subtitle = element_text(size = 13, hjust = 0.5, color = "gray")
        )
      return(p_empty)
    }

    tick_breaks <- seq_len(k_max)
    label_last <- paste0("\u2265", k_max)
    ticktexts <- c(as.character(seq_len(k_max - 1)), label_last)

    # Choose center line: use mean if present, else median
    y_center <- if (!is.null(df_prof$mean)) df_prof$mean else df_prof$median

    # Build stat columns for the line/ribbon
    stat_cols <- intersect(colnames(df_prof), c("mean", "median"))
    line_stats <- if (length(stat_cols)) {
      df_prof %>%
        dplyr::select(k, dplyr::all_of(stat_cols)) %>%
        tidyr::pivot_longer(cols = dplyr::all_of(stat_cols), names_to = "stat", values_to = "value") %>%
        dplyr::filter(!is.na(value)) %>%
        dplyr::mutate(stat = factor(stat, levels = stat_cols))
    } else {
      NULL
    }

    iqr_fill <- lighten_hex(line_color, 0.55)

    p <- ggplot(df_prof, aes(x = k)) +
      geom_ribbon(aes(ymin = q1, ymax = q3, fill = "IQR"), alpha = 0.25, show.legend = TRUE, key_glyph = "rect") +
      scale_y_continuous(limits = c(0, 100)) +
      scale_x_continuous(breaks = tick_breaks, labels = ticktexts) +
      scale_fill_manual(values = c("IQR" = iqr_fill), name = "") +
      labs(title = title, x = "Number of exons", y = y_label) +
      theme_classic(base_size = 14) +
      theme(
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
        axis.title = element_text(size = 18),
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        legend.position = "bottom",
        legend.text = element_text(size = 14)
      )

    if (!is.null(line_stats) && nrow(line_stats) > 0) {
      line_palette <- setNames(rep(line_color, length(stat_cols)), stat_cols)
      linetype_values <- c("mean" = "solid", "median" = "dashed")
      legend_linewidths <- c("mean" = 1.2, "median" = 1.0)
      if (!"mean" %in% stat_cols) {
        linetype_values <- linetype_values[names(linetype_values) != "mean"]
        legend_linewidths <- legend_linewidths[names(legend_linewidths) != "mean"]
      }
      if (!"median" %in% stat_cols) {
        linetype_values <- linetype_values[names(linetype_values) != "median"]
        legend_linewidths <- legend_linewidths[names(legend_linewidths) != "median"]
      }
      p <- p +
        geom_line(data = line_stats, aes(x = k, y = value, linetype = stat, color = stat, linewidth = stat)) +
        scale_color_manual(values = line_palette, name = "") +
        scale_linetype_manual(values = linetype_values, name = "") +
        scale_linewidth_manual(values = legend_linewidths, name = "")
    }

    return(p)
  }

  # Basic cell information

  common_plot_args <- list(
    violin_alpha = 0.5,
    box_alpha = 0.3,
    box_width = 0.05,
    violin_outline_fill = FALSE,
    box_outline_default = "black",
    log_scale = TRUE,
    adjust = 1
  )

  # 1. Number of Reads Across Cells
  cfg_reads <- list(
    column = count_col,
    name = "gg_reads_in_cells",
    title = paste0("Number of ", count_label_plural, "\nAcross Cells"),
    fill = "#CC6633",
    y_label = count_axis_label,
    x_label = "Cells",
    plot_args = common_plot_args
  )
  single_violin(SQANTI_cell_summary, cfg_reads)

  # 1b. Number of Isoforms Across Cells (isoforms mode only). The isoforms-mode
  # counterpart of the UJC violin below: count_col above is the FL sum (transcript
  # copies), this is how many distinct collapsed models were detected in the cell.
  if (mode == "isoforms" && "Isoforms_in_cell" %in% names(SQANTI_cell_summary) &&
      !all(is.na(SQANTI_cell_summary$Isoforms_in_cell)) &&
      max(SQANTI_cell_summary$Isoforms_in_cell, na.rm = TRUE) > 0) {
    cfg_isoforms <- list(
      column = "Isoforms_in_cell",
      name = "gg_isoforms_in_cells",
      title = "Number of Isoforms\nAcross Cells",
      fill = "#CC6633",
      y_label = "Isoforms, count",
      x_label = "Cells",
      plot_args = common_plot_args
    )
    single_violin(SQANTI_cell_summary, cfg_isoforms)
  }

  # 2. Number of UMIs Across Cells (only if not isoforms mode)
  if (mode != "isoforms") {
    cfg_umis <- list(
      column = "UMIs_in_cell",
      name = "gg_umis_in_cells",
      title = "Number of UMIs\nAcross Cells",
      fill = "#CC6633",
      y_label = "UMIs, count",
      x_label = "Cells",
      plot_args = common_plot_args
    )
    single_violin(SQANTI_cell_summary, cfg_umis)
  }

  # 3. Number of Genes Across Cells
  cfg_genes <- list(
    column = "Genes_in_cell",
    name = "gg_genes_in_cells",
    title = "Number of Genes\nAcross Cells",
    fill = "#CC6633",
    y_label = "Genes, count",
    x_label = "Cells",
    plot_args = common_plot_args
  )
  single_violin(SQANTI_cell_summary, cfg_genes)

  # 4. Number of Unique Junction Chains Across Cells
  if (mode != "isoforms" && "UJCs_in_cell" %in% names(SQANTI_cell_summary) && !all(is.na(SQANTI_cell_summary$UJCs_in_cell)) && max(SQANTI_cell_summary$UJCs_in_cell, na.rm = TRUE) > 0) {
    cfg_ujcs <- list(
      column = "UJCs_in_cell",
      name = "gg_JCs_in_cell",
      title = "Number of Unique Junction\nChains Across Cells",
      fill = "#CC6633",
      y_label = "UJCs, count",
      x_label = "Cells",
      plot_args = common_plot_args
    )
    single_violin(SQANTI_cell_summary, cfg_ujcs)
  }

  pivot_defaults <- list(
    violin_alpha = 0.5,
    box_alpha = 0.3,
    box_width = 0.05,
    violin_outline_fill = FALSE,
    box_outline_default = "black"
  )
  pivot_violin(SQANTI_cell_summary, list(
    name = "gg_annotation_of_genes_in_cell",
    columns = c("Annotated_genes", "Novel_genes"),
    title = "Number of Known/Novel Genes\nAcross Cells",
    x_labels = c("Annotated Genes", "Novel Genes"),
    # Annotated_genes/Novel_genes are distinct gene ids per cell, not reads --
    # the percentage figure built from the same two columns below says "Genes"
    # already.
    y_label = "Genes, count",
    fill_map = c("Annotated_genes" = fill_color_orange, "Novel_genes" = fill_color_orange),
    plot_args = c(pivot_defaults, list(log_scale = TRUE))
  ))

  if ("Genes_in_cell" %in% colnames(SQANTI_cell_summary)) {
    SQANTI_cell_summary$Annotated_genes_perc <- ifelse(
      SQANTI_cell_summary$Genes_in_cell > 0,
      100 * SQANTI_cell_summary$Annotated_genes / SQANTI_cell_summary$Genes_in_cell,
      0
    )
    SQANTI_cell_summary$Novel_genes_perc <- ifelse(
      SQANTI_cell_summary$Genes_in_cell > 0,
      100 * SQANTI_cell_summary$Novel_genes / SQANTI_cell_summary$Genes_in_cell,
      0
    )

    pivot_violin(SQANTI_cell_summary, list(
      name = "gg_annotation_of_genes_percent_in_cell",
      columns = c("Annotated_genes_perc", "Novel_genes_perc"),
      title = "Percentage of Known/Novel Genes Across Cells",
      x_labels = c("Annotated Genes", "Novel Genes"),
      y_label = "Genes, %",
      fill_map = c("Annotated_genes_perc" = fill_color_orange, "Novel_genes_perc" = fill_color_orange),
      plot_args = pivot_defaults
    ))
  }

  # 5. Percentage of Reads/Counts from Known/Novel Genes Across Cells
  # (Enabled for both reads and isoforms modes)
  {
    # Annotated/Novel per-cell counts are provided directly by cell_metrics, so we
    # no longer re-explode CB/FL here -- we just read the columns and take the ratio.
    # Column names follow the mode convention: Annotated_genes_reads (reads mode) /
    # Annotated_genes_counts (isoforms mode), via count_label_plural_lower.
    anno_genes_col <- paste0("Annotated_genes_", count_label_plural_lower)
    novel_genes_col <- paste0("Novel_genes_", count_label_plural_lower)
    SQANTI_cell_summary$Annotated_reads_perc <- 100 * SQANTI_cell_summary[[anno_genes_col]] / SQANTI_cell_summary[[count_col]]
    SQANTI_cell_summary$Novel_reads_perc <- 100 * SQANTI_cell_summary[[novel_genes_col]] / SQANTI_cell_summary[[count_col]]

    SQANTI_cell_summary$Annotated_reads_perc <- ifelse(is.na(SQANTI_cell_summary$Annotated_reads_perc) | is.infinite(SQANTI_cell_summary$Annotated_reads_perc), 0, SQANTI_cell_summary$Annotated_reads_perc)
    SQANTI_cell_summary$Novel_reads_perc <- ifelse(is.na(SQANTI_cell_summary$Novel_reads_perc) | is.infinite(SQANTI_cell_summary$Novel_reads_perc), 0, SQANTI_cell_summary$Novel_reads_perc)

    pivot_violin(SQANTI_cell_summary, list(
      name = "gg_annotation_of_reads_in_cell",
      columns = c("Annotated_reads_perc", "Novel_reads_perc"),
      title = paste("Percentage of", count_label_plural, "from Known/Novel Genes Across Cells"),
      x_labels = c("Annotated Genes", "Novel Genes"),
      y_label = paste(count_label_plural, ", %", sep = ""),
      fill_map = c("Annotated_reads_perc" = fill_color_orange, "Novel_reads_perc" = fill_color_orange),
      plot_args = pivot_defaults
    ))
  }

  single_violin(SQANTI_cell_summary, list(
    name = "gg_MT_perc",
    column = "MT_perc",
    title = paste("Mitochondrial", count_label_plural, "Across Cells"),
    x_labels = c("Cell"),
    y_label = paste(count_label_plural, ", %", sep = ""),
    fill = "#CC6633",
    plot_args = common_plot_args
  ))

  ### Gene Distribution by Count Bins (annotated genes only) ###
  ##############################################################

  # cell_metrics stores per-cell gene COUNTS in 11 bins: columns *_bin_1..*_bin_10
  # and *_bin_10plus. Two families:
  #   * abundance  -> anno_gene_reads_bin_* (reads) / anno_gene_counts_bin_*
  #                   (isoforms), via count_label_plural_lower.
  #   * isoforms   -> anno_gene_isoforms_bin_* (isoforms mode only).
  # Novel genes are no longer binned. We read these columns directly -- no CB/FL
  # explosion -- and turn each into a one-violin-per-bin distribution.
  bin_keys <- c(as.character(1:10), "10plus")

  # Abundance labels adapt to whether the quantification holds non-integer values:
  # exact integers (1..10,>10) when all counts are whole, half-open intervals
  # ((0,1]..(9,10],>10) when any are fractional (EM, or equal division of ambiguous
  # reads among transcript models -- possible even in "deterministic" tools). This is
  # a per-sample property, detected from the per-cell total abundance (count_col =
  # sum of FL) rather than stored as a non-informative per-cell column.
  exact_bin_labels <- c(as.character(1:10), ">10")
  interval_bin_labels <- c(sprintf("(%d,%d]", 0:9, 1:10), ">10")
  quant_vals <- suppressWarnings(as.numeric(SQANTI_cell_summary[[count_col]]))
  quant_vals <- quant_vals[is.finite(quant_vals)]
  is_integer_quant <- length(quant_vals) == 0 ||
    all(abs(quant_vals - round(quant_vals)) < 1e-9)
  abundance_bin_labels <- if (is_integer_quant) exact_bin_labels else interval_bin_labels

  # Build a one-violin-per-bin plot (% of a cell's annotated genes per bin) from a
  # set of 11 count columns sharing col_prefix (+ bin_keys).
  build_gene_bin_violin <- function(col_prefix, plot_title, bin_labels, fill_hex) {
    count_cols <- paste0(col_prefix, bin_keys)
    # Gene COUNTS per bin as a cells x nbin matrix (missing columns -> 0).
    mat <- do.call(cbind, lapply(count_cols, function(cn) {
      if (cn %in% colnames(SQANTI_cell_summary)) as.numeric(SQANTI_cell_summary[[cn]])
      else rep(0, nrow(SQANTI_cell_summary))
    }))
    # Row-normalize to "% of the cell's annotated genes in each bin" (cells with no
    # annotated genes -> NA in every bin, so they leave the violins rather than
    # piling onto 0 and making the row sum to 0 instead of 100). Done in WIDE form
    # so each bin's percentages stay aligned to their bin. A stacked
    # group_by(CB) %>% mutate(ifelse(sum(num_genes)>0, ...)) is WRONG here: the
    # scalar condition makes ifelse() return a length-1 result per cell (bin_1's
    # value), which dplyr then recycles across all of that cell's bins.
    totals <- rowSums(mat)
    pct <- 100 * mat / ifelse(totals > 0, totals, 1)
    pct[totals == 0, ] <- NA_real_
    df_long <- data.frame(
      Variable = factor(rep(bin_labels, each = nrow(mat)), levels = bin_labels),
      Value = as.vector(pct)
    )
    build_violin_plot(
      df_long,
      title = plot_title,
      x_labels = as.character(bin_labels),
      fill_map = setNames(rep(fill_hex, length(bin_labels)), bin_labels),
      y_label = "Genes, %",
      legend = FALSE,
      ylim = c(0, 100),
      violin_alpha = 0.5,
      box_alpha = 0.3,
      box_width = 0.05,
      x_tickangle = 45,
      box_outline_default = "black",
      violin_outline_fill = FALSE
    )
  }

  # Abundance: annotated genes by (read/count) count bins -- both modes.
  gg_read_bins_all <<- build_gene_bin_violin(
    col_prefix = paste0("anno_gene_", count_label_plural_lower, "_bin_"),
    plot_title = paste("Distribution of Annotated Genes by", count_bins_label, "Across Cells"),
    bin_labels = abundance_bin_labels,
    fill_hex = "#CC6633"
  )

  # Unique isoforms per gene (isoforms mode only): distinct models per annotated
  # gene -- always integer counts, so exact labels.
  if (mode == "isoforms") {
    gg_isoform_bins <<- build_gene_bin_violin(
      col_prefix = "anno_gene_isoforms_bin_",
      plot_title = "Distribution of Annotated Genes by Isoform Count Bins Across Cells",
      bin_labels = exact_bin_labels,
      fill_hex = "#e37744"
    )
  }

  # UJC bins (combined) using jxn strings per gene per CB
  if (mode != "isoforms") {
    ujc_bin_label <- function(n) {
      if (is.na(n)) {
        return(NA_character_)
      }
      if (n == 1) {
        return("1")
      }
      if (n >= 2 && n <= 3) {
        return("2-3")
      }
      if (n >= 4 && n <= 5) {
        return("4-5")
      }
      return(">=6")
    }
    ujc_bin_levels <- c("1", "2-3", "4-5", ">=6")

    # Check if jxn_string exists (it won't if --skip_hash was used)
    if ("jxn_string" %in% colnames(Classification_file)) {
      ujc_by_cb <- Classification_file %>%
        filter(!is.na(CB), CB != "unassigned", !is.na(associated_gene), exons > 1) %>%
        group_by(CB, associated_gene) %>%
        summarise(ujc_per_gene = dplyr::n_distinct(jxn_string), .groups = "drop") %>%
        mutate(bin = vapply(ujc_per_gene, ujc_bin_label, character(1))) %>%
        filter(!is.na(bin))
    } else {
      ujc_by_cb <- data.frame()
    }

    if (nrow(ujc_by_cb) > 0) {
      # For reads mode, filter for Annotated genes only
      if (mode == "reads") {
        ujc_by_cb <- ujc_by_cb %>%
          mutate(gene_type = ifelse(grepl("^novel", associated_gene), "Novel", "Annotated")) %>%
          filter(gene_type == "Annotated")

        plot_title_ujc_all <- "Distribution of Annotated Genes by UJC Count Bins Across Cells"
      } else {
        plot_title_ujc_all <- "Distribution of Genes by UJC Count Bins Across Cells"
      }

      ujc_bins_all <- ujc_by_cb %>%
        group_by(CB, bin) %>%
        summarise(num_genes = n(), .groups = "drop") %>%
        group_by(CB) %>%
        mutate(percentage = 100 * num_genes / sum(num_genes)) %>%
        ungroup() %>%
        tidyr::complete(CB, bin = ujc_bin_levels, fill = list(num_genes = 0, percentage = 0))

      ujc_bins_all$bin <- factor(ujc_bins_all$bin, levels = ujc_bin_levels)

      {
        df_long <- data.frame(
          Variable = factor(ujc_bins_all$bin, levels = ujc_bin_levels),
          Value = ujc_bins_all$percentage
        )
      }
      fill_map <- setNames(rep("#CC6633", length(ujc_bin_levels)), ujc_bin_levels)
      gg_ujc_bins_all <<- build_violin_plot(
        df_long,
        title = plot_title_ujc_all,
        x_labels = as.character(ujc_bin_levels),
        fill_map = fill_map,
        y_label = "Genes, %",
        legend = FALSE,
        ylim = c(0, 100),
        violin_alpha = 0.5,
        box_alpha = 0.3,
        box_width = 0.05,
        x_tickangle = 45,
        box_outline_default = "black",
        violin_outline_fill = FALSE
      )
    }
  }

  # Mitochondrial percentage in cell
  {
    df_long <- data.frame(Variable = "MT_perc", Value = SQANTI_cell_summary$MT_perc)
    df_long$Variable <- factor(df_long$Variable, levels = "MT_perc")
    fill_map <- c("MT_perc" = fill_color_orange)
    x_labels <- c("Cell")
    gg_MT_perc <<- build_violin_plot(
      df_long,
      title = paste("Mitochondrial", count_label_plural, "\nAcross Cells"),
      x_labels = x_labels,
      fill_map = fill_map,
      y_label = paste(count_label_plural, ", %", sep = ""),
      legend = FALSE,
      violin_alpha = 0.5,
      box_alpha = 0.3,
      box_width = 0.05,
      box_outline_default = "black",
      violin_outline_fill = FALSE,
      x_tickangle = 45
    )
  }

  #  Mono/multi-exon prop novel vs annotated genes

  ### Length distribution ###
  ###########################

  # Compact helpers for repeated per-category and length plots
  cat_tags <- c("FSM", "ISM", "NIC", "NNC", "Genic", "Antisense", "Fusion", "Intergenic", "Genic_intron")
  cat_labels_pretty <- c("FSM", "ISM", "NIC", "NNC", "Genic\nGenomic", "Antisense", "Fusion", "Intergenic", "Genic\nIntron")
  cat_fill_map <- c(FSM = "#6BAED6", ISM = "#FC8D59", NIC = "#78C679", NNC = "#EE6A50", Genic = "#969696", Antisense = "#66C2A4", Fusion = "goldenrod1", Intergenic = "darksalmon", Genic_intron = "#41B6C4")
  structural_category_map <- c(
    "full-splice_match" = "FSM",
    "incomplete-splice_match" = "ISM",
    "novel_in_catalog" = "NIC",
    "novel_not_in_catalog" = "NNC",
    "genic" = "Genic",
    "antisense" = "Antisense",
    "fusion" = "Fusion",
    "intergenic" = "Intergenic",
    "genic_intron" = "Genic_intron"
  )
  structural_category_levels <- unname(structural_category_map)

  # Build the per-(cell, structural category) junction-type percentages consumed by the
  # "Junctions by Structural Category" violins, directly from the per-cell cell-summary
  # columns written by cell_metrics ({tag}_{jtype}_junctions counts). Replaces the old
  # per-report re-explosion of the junctions + classification tables. Returns a long
  # frame (one row per cell x category) with the four *Perc columns; a percentage is NA
  # when a cell has no junctions of that category (excluded from the violin), matching
  # the previous behaviour.
  build_junc_cat_long <- function(summ) {
    jtypes <- c("known_canonical", "known_non_canonical", "novel_canonical", "novel_non_canonical")
    cb_col <- if ("CB" %in% names(summ)) summ$CB else seq_len(nrow(summ))
    parts <- lapply(structural_category_levels, function(tag) {
      cols <- paste0(tag, "_", jtypes, "_junctions")
      vals <- lapply(cols, function(cn) {
        if (cn %in% names(summ)) suppressWarnings(as.numeric(summ[[cn]])) else rep(0, nrow(summ))
      })
      names(vals) <- jtypes
      total <- vals$known_canonical + vals$known_non_canonical +
               vals$novel_canonical + vals$novel_non_canonical
      data.frame(
        CB      = cb_col,
        cat_key = tag,
        KnownCanonicalPerc    = ifelse(total > 0, 100 * vals$known_canonical     / total, NA_real_),
        KnownNonCanonicalPerc = ifelse(total > 0, 100 * vals$known_non_canonical / total, NA_real_),
        NovelCanonicalPerc    = ifelse(total > 0, 100 * vals$novel_canonical     / total, NA_real_),
        NovelNonCanonicalPerc = ifelse(total > 0, 100 * vals$novel_non_canonical / total, NA_real_),
        stringsAsFactors = FALSE
      )
    })
    do.call(rbind, parts)
  }

  # Build violin across categories and assign to a global name
  # Helper: build 9 tag column names from suffix (e.g. "_intrapriming_prop")
  cat_cols <- function(suffix) paste0(cat_tags, suffix)
  # Length plot generator and variable name mapping
  cat_var_base <- c(FSM = "FSM", ISM = "ISM", NIC = "NIC", NNC = "NNC", Genic = "genic", Antisense = "antisense", Fusion = "fusion", Intergenic = "intergenic", Genic_intron = "genic_intron")
  make_len_plot <- function(prefix, pretty, color, mono = FALSE) {
    var_nm <- if (mono) paste0("gg_", cat_var_base[[prefix]], "_mono_read_distr") else paste0("gg_", cat_var_base[[prefix]], "_read_distr")
    title_txt <- if (mono) paste0(pretty, " Mono-exonic ", entity_label, " Lengths Distribution Across Cells") else paste0(pretty, " ", entity_label_plural, " Length Distribution Across Cells")
    assign(var_nm, build_len_violin_for_prefix(
      SQANTI_cell_summary,
      prefix = prefix,
      title = title_txt,
      fill_color = color,
      box_fill = color,
      mono = mono,
      violin_alpha = 0.7,
      box_alpha = 0.3,
      box_outline_color = if (prefix %in% c("Genic")) "grey90" else "grey20",
      violin_outline_fill = TRUE
    ), envir = .GlobalEnv)
  }

  # Bulk distributions
  bulk_len_breaks <- c(50, 100, 250, 500, 1000, 2000, 5000, 10000, 20000, 50000)

  # Weighted by count: one row is an isoform in isoforms mode, so unweighted it would
  # count models. In reads mode count is 1.
  # A ggplot keeps its data until it is printed, so each one gets only the columns it maps.
  gg_bulk_all_reads <<- ggplot(Classification_file[Classification_file$length > 0, c("length", "count")],
                               aes(x = length, weight = count)) +
    geom_histogram(bins = 80, fill = "#CC6633", color = "black", alpha = 0.5) +
    scale_x_log10(breaks = bulk_len_breaks, labels = scales::comma) +
    annotation_logticks(sides = "b") +
    coord_cartesian(clip = "off") +
    labs(
      title = paste("All", entity_label, "Lengths Distribution"),
      x = "Length, bp",
      y = count_axis_label
    ) +
    theme_classic() +
    theme(
      legend.position = "none",
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      plot.margin = margin(t = 40, r = 20, b = 5, l = 5, unit = "pt"),
      axis.title = element_text(size = 18),
      axis.text.y = element_text(size = 16),
      axis.text.x = element_text(size = 16, angle = 35, hjust = 1)
    )

  # Bulk read length distribution by structural category
  Classification_file$structural_category <- factor(
    Classification_file$structural_category,
    levels = c(
      "full-splice_match",
      "incomplete-splice_match",
      "novel_in_catalog",
      "novel_not_in_catalog",
      "genic",
      "antisense",
      "fusion",
      "intergenic",
      "genic_intron"
    )
  )

  structural_category_labels <- c(
    "full-splice_match" = "FSM",
    "incomplete-splice_match" = "ISM",
    "novel_in_catalog" = "NIC",
    "novel_not_in_catalog" = "NNC",
    "genic" = "Genic Genomic",
    "antisense" = "Antisense",
    "fusion" = "Fusion",
    "intergenic" = "Intergenic",
    "genic_intron" = "Genic Intron"
  )
  structural_category_palette <- c(
    "FSM" = "#6BAED6",
    "ISM" = "#FC8D59",
    "NIC" = "#78C679",
    "NNC" = "#EE6A50",
    "Genic Genomic" = "#969696",
    "Antisense" = "#66C2A4",
    "Fusion" = "goldenrod1",
    "Intergenic" = "darksalmon",
    "Genic Intron" = "#41B6C4"
  )
  Classification_file$structural_category_pretty <- structural_category_labels[as.character(Classification_file$structural_category)]
  Classification_file$structural_category_pretty <- factor(
    Classification_file$structural_category_pretty,
    levels = names(structural_category_palette)
  )

  gg_bulk_length_by_category <<- ggplot(Classification_file[Classification_file$length > 0,
                                                            c("length", "count", "structural_category_pretty")], aes(x = length, color = structural_category_pretty, weight = count)) +
    geom_freqpoly(bins = 80, linewidth = 1.2, na.rm = TRUE) +
    labs(
      title = paste("All", entity_label, "Lengths Distribution by Structural Category"),
      x = "Length, bp",
      y = count_axis_label,
      color = NULL
    ) +
    theme_classic(base_size = 16) +
    scale_color_manual(values = structural_category_palette, drop = FALSE) +
    scale_x_log10(breaks = bulk_len_breaks, labels = scales::comma) +
    annotation_logticks(sides = "b") +
    coord_cartesian(clip = "off") +
    theme(
      legend.position = "bottom",
      legend.title = element_blank(),
      legend.key.size = unit(0.8, "cm"),
      legend.text = element_text(size = 14),
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      plot.margin = margin(t = 40, r = 20, b = 5, l = 5, unit = "pt"),
      axis.title = element_text(size = 18),
      axis.text.y = element_text(size = 16),
      axis.text.x = element_text(size = 16, angle = 35, hjust = 1)
    ) +
    guides(color = guide_legend(nrow = 2))

  # Mono vs multi-exon classification for length
  Classification_file$exons <- as.numeric(Classification_file$exons)

  gg_bulk_length_by_exon_type <<- ggplot(
    Classification_file[Classification_file$length > 0, c("length", "count", "exons")],
    aes(x = length, color = ifelse(exons == 1, "Mono-Exon", "Multi-Exon"), weight = count)
  ) +
    geom_freqpoly(bins = 80, linewidth = 1.2, na.rm = TRUE) +
    labs(
      title = paste("Mono- vs Multi- Exon", entity_label, "Lengths Distribution"),
      x = "Length, bp",
      y = count_axis_label,
      color = NULL
    ) +
    theme_classic(base_size = 16) +
    scale_color_manual(
      values = c("Multi-Exon" = "#3B0057", "Mono-Exon" = "#FFE44C")
    ) +
    scale_x_log10(breaks = bulk_len_breaks, labels = scales::comma) +
    annotation_logticks(sides = "b") +
    coord_cartesian(clip = "off") +
    theme(
      legend.position = "bottom",
      legend.title = element_blank(),
      legend.key.size = unit(1, "cm"),
      legend.text = element_text(size = 14),
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      plot.margin = margin(t = 40, r = 20, b = 5, l = 5, unit = "pt"),
      axis.title = element_text(size = 18),
      axis.text.y = element_text(size = 16),
      axis.text.x = element_text(size = 16, angle = 35, hjust = 1)
    )

  # Cell-level length distributions (all + mono)
  gg_read_distr <<- build_len_violin_for_prefix(
    SQANTI_cell_summary,
    prefix = "Total",
    title = paste(entity_label_plural, "Length Distribution Across Cells"),
    fill_color = "#CC6633",
    box_fill = "#CC6633",
    mono = FALSE,
    violin_alpha = 0.7,
    box_alpha = 0.6,
    box_outline_color = "grey20",
    violin_outline_fill = FALSE
  )

  # Mono-exon length distribution per break
  gg_read_distr_mono <<- build_len_violin_for_prefix(
    SQANTI_cell_summary,
    prefix = "Total",
    title = paste("Mono-exonic", entity_label_plural, "Length Distribution Across Cells"),
    fill_color = "#CC6633",
    box_fill = "#CC6633",
    mono = TRUE,
    violin_alpha = 0.7,
    box_alpha = 0.6,
    box_outline_color = "grey20",
    violin_outline_fill = FALSE
  )

  # Per-category length distributions via loop
  len_specs <- list(
    list(tag = "FSM", pretty = "FSM", color = "#6BAED6"),
    list(tag = "ISM", pretty = "ISM", color = "#FC8D59"),
    list(tag = "NIC", pretty = "NIC", color = "#78C679"),
    list(tag = "NNC", pretty = "NNC", color = "#EE6A50"),
    list(tag = "Genic", pretty = "Genic", color = "#969696"),
    list(tag = "Antisense", pretty = "Antisense", color = "#66C2A4"),
    list(tag = "Fusion", pretty = "Fusion", color = "goldenrod1"),
    list(tag = "Intergenic", pretty = "Intergenic", color = "darksalmon"),
    list(tag = "Genic_intron", pretty = "Genic Intron", color = "#41B6C4")
  )
  for (sp in len_specs) {
    make_len_plot(sp$tag, sp$pretty, sp$color, mono = FALSE)
  }
  for (sp in len_specs) {
    # Mono versions where meaningful (skip NNC and Fusion for PDF)
    if (sp$tag %in% c("NNC", "Fusion")) next
    make_len_plot(sp$tag, sp$pretty, sp$color, mono = TRUE)
  }

  ### Reference coverage across categories ###
  ############################################

  {
    # Only FSM and ISM have a meaningful ref_length association; other categories are excluded.
    cols <- c("FSM_ref_coverage_prop", "ISM_ref_coverage_prop")
    gg_SQANTI_pivot <- pivot_long(SQANTI_cell_summary, cols)
    fill_map <- c("FSM_ref_coverage_prop" = "#6BAED6", "ISM_ref_coverage_prop" = "#FC8D59")
    x_labels <- c("FSM", "ISM")
    # Build dynamic title using cutoff from cell summary
    ref_cov_min_pct <- if ("ref_cov_min_pct" %in% colnames(SQANTI_cell_summary)) {
      vals <- unique(stats::na.omit(SQANTI_cell_summary$ref_cov_min_pct))
      if (length(vals) > 0) as.numeric(vals[1]) else NA_real_
    } else {
      NA_real_
    }
    pct_lbl <- if (is.finite(ref_cov_min_pct)) {
      if (abs(ref_cov_min_pct - round(ref_cov_min_pct)) < 1e-6) sprintf("%.0f", ref_cov_min_pct) else sprintf("%.1f", ref_cov_min_pct)
    } else {
      NULL
    }
    title_txt <- if (!is.null(pct_lbl)) {
      paste0(count_label_plural, " with Coverage >=", pct_lbl, "% of the Reference Transcript Length\nby Structural Category Across Cells")
    } else {
      "Reference Transcript Length Coverage\nby Structural Category Across Cells"
    }
    gg_ref_coverage_across_category <<- build_violin_plot(
      gg_SQANTI_pivot,
      title = title_txt,
      x_labels = x_labels,
      fill_map = fill_map,
      y_label = paste(count_label_plural, ", %", sep = ""),
      legend = FALSE,
      violin_outline_fill = TRUE
    )
  }

  # Meta-transcript body coverage profile (bulk, not per-cell)
  gg_meta_transcript_coverage <<- build_meta_coverage_plot(Classification_file)

  # Reference Transcriptome vs Sample length distribution (both isoforms and reads modes)
  gg_isoforms_ref_vs_sample_lengths <<- build_ref_vs_sample_lengths(Classification_file, ref_gtf_path, mode)

  ### Structural categories ###

  category_fill_map <- c(
    "FSM_prop" = "#6BAED6", "ISM_prop" = "#FC8D59", "NIC_prop" = "#78C679", "NNC_prop" = "#EE6A50",
    "Genic_Genomic_prop" = "#969696", "Antisense_prop" = "#66C2A4", "Fusion_prop" = "goldenrod1",
    "Intergenic_prop" = "darksalmon", "Genic_intron_prop" = "#41B6C4"
  )
  pivot_violin(SQANTI_cell_summary, list(
    name = "gg_SQANTI_across_category",
    columns = names(category_fill_map),
    title = "Structural Categories Distribution Across Cells",
    x_labels = cat_labels_pretty,
    y_label = paste(count_label_plural, ", %", sep = ""),
    fill_map = category_fill_map,
    plot_args = list(override_outline_vars = c("Genic_Genomic_prop"), violin_outline_fill = TRUE)
  ))

  #  Coding/non-coding across structural categories (change it in the future to a combine plot)
  if (include_ORF) {
    # Update to new column naming convention: {tag}_coding_prop
    # Explicitly define columns to match cell_metrics.py output (lowercase for non-canonical categories)
    coding_cols <- c(
      "FSM_coding_prop", "ISM_coding_prop", "NIC_coding_prop", "NNC_coding_prop",
      "genic_coding_prop", "antisense_coding_prop", "fusion_coding_prop",
      "intergenic_coding_prop", "genic_intron_coding_prop"
    )
    coding_fill_map <- c(
      "FSM_coding_prop" = "#6BAED6",
      "ISM_coding_prop" = "#FC8D59",
      "NIC_coding_prop" = "#78C679",
      "NNC_coding_prop" = "#EE6A50",
      "genic_coding_prop" = "#969696",
      "antisense_coding_prop" = "#66C2A4",
      "fusion_coding_prop" = "goldenrod1",
      "intergenic_coding_prop" = "darksalmon",
      "genic_intron_coding_prop" = "#41B6C4"
    )

    pivot_violin(SQANTI_cell_summary, list(
      name = "gg_coding_across_category",
      columns = names(coding_fill_map),
      title = "Coding Proportion of Structural Categories Distribution Across Cells",
      x_labels = cat_labels_pretty,
      y_label = paste(count_label_plural, ", %", sep = ""),
      fill_map = coding_fill_map,
      plot_args = list(override_outline_vars = c("genic_coding_prop"), violin_outline_fill = TRUE)
    ))

    # Define colors for non-coding (same as coding but will use alpha)
    noncoding_fill_map <- c(
      "FSM_non_coding_prop" = "#6BAED6",
      "ISM_non_coding_prop" = "#FC8D59",
      "NIC_non_coding_prop" = "#78C679",
      "NNC_non_coding_prop" = "#EE6A50",
      "genic_non_coding_prop" = "#969696",
      "antisense_non_coding_prop" = "#66C2A4",
      "fusion_non_coding_prop" = "goldenrod1",
      "intergenic_non_coding_prop" = "darksalmon",
      "genic_intron_non_coding_prop" = "#41B6C4"
    )

    pivot_violin(SQANTI_cell_summary, list(
      name = "gg_non_coding_across_category",
      columns = names(noncoding_fill_map),
      title = "Non-coding Proportion of Structural Categories Distribution Across Cells",
      x_labels = cat_labels_pretty,
      y_label = paste(count_label_plural, ", %", sep = ""),
      fill_map = noncoding_fill_map,
      plot_args = list(
        override_outline_vars = c(),
        violin_outline_fill = TRUE,
        violin_alpha = 0.4,
        box_alpha = 0.1
      )
    ))
  } # End of if (include_ORF)

  subcategory_configs <- list(
    list(
      name = "gg_SQANTI_across_FSM",
      columns = c(
        "FSM_alternative_3end_prop", "FSM_alternative_3end5end_prop", "FSM_alternative_5end_prop",
        "FSM_reference_match_prop", "FSM_mono_exon_prop"
      ),
      title = "FSM Structural Subcategories Distribution Across Cells",
      x_labels = c("Alternative 3'end", "Alternative 3'5'end", "Alternative 5'end", "Reference match", "Mono-exon"),
      fill_map = c(
        "FSM_alternative_3end_prop" = "#02314d", "FSM_alternative_3end5end_prop" = "#0e5a87",
        "FSM_alternative_5end_prop" = "#7ccdfc", "FSM_reference_match_prop" = "#c4e1f2",
        "FSM_mono_exon_prop" = "#cec2d2"
      ),
      plot_args = list(override_outline_vars = c("FSM_alternative_3end_prop", "FSM_alternative_3end5end_prop"), violin_outline_fill = TRUE)
    ),
    list(
      name = "gg_SQANTI_across_ISM",
      columns = c(
        "ISM_3prime_fragment_prop", "ISM_internal_fragment_prop", "ISM_5prime_fragment_prop",
        "ISM_intron_retention_prop", "ISM_mono_exon_prop"
      ),
      title = "ISM Structural Subcategories Distribution Across Cells",
      x_labels = c("3' fragment", "Internal fragment", "5' fragment", "Intron retention", "Mono-exon"),
      fill_map = c(
        "ISM_3prime_fragment_prop" = "#c4531d", "ISM_internal_fragment_prop" = "#e37744",
        "ISM_5prime_fragment_prop" = "#e0936e", "ISM_intron_retention_prop" = "#81eb82",
        "ISM_mono_exon_prop" = "#cec2d2"
      ),
      plot_args = list(override_outline_vars = c("ISM_3prime_fragment_prop", "ISM_internal_fragment_prop"), violin_outline_fill = TRUE)
    ),
    list(
      name = "gg_SQANTI_across_NIC",
      columns = c(
        "NIC_combination_of_known_junctions_prop", "NIC_combination_of_known_splicesites_prop",
        "NIC_intron_retention_prop", "NIC_mono_exon_by_intron_retention_prop", "NIC_mono_exon_prop"
      ),
      title = "NIC Structural Subcategories Distribution Across Cells",
      x_labels = c("Comb. of annot. junctions", "Comb. of annot. splice sites", "Intron retention", "Mono-exon by intron ret.", "Mono-exon"),
      fill_map = c(
        "NIC_combination_of_known_junctions_prop" = "#014d02", "NIC_combination_of_known_splicesites_prop" = "#379637",
        "NIC_intron_retention_prop" = "#81eb82", "NIC_mono_exon_by_intron_retention_prop" = "#4aaa72",
        "NIC_mono_exon_prop" = "#cec2d2"
      ),
      plot_args = list(
        override_outline_vars = c(
          "NIC_combination_of_known_junctions_prop", "NIC_combination_of_known_splicesites_prop",
          "NIC_mono_exon_by_intron_retention_prop", "NIC_mono_exon_prop"
        ),
        violin_outline_fill = TRUE
      )
    ),
    list(
      name = "gg_SQANTI_across_NNC",
      columns = c("NNC_at_least_one_novel_splicesite_prop", "NNC_intron_retention_prop"),
      title = "NNC Structural Subcategories Distribution Across Cells",
      x_labels = c("At least\n1 annot. don./accept.", "Intron retention"),
      fill_map = c("NNC_at_least_one_novel_splicesite_prop" = "#32734d", "NNC_intron_retention_prop" = "#81eb82"),
      plot_args = list(override_outline_vars = c("NNC_at_least_one_novel_splicesite_prop"), violin_outline_fill = TRUE)
    ),
    list(
      name = "gg_SQANTI_across_Fusion",
      columns = c("Fusion_intron_retention_prop", "Fusion_multi_exon_prop"),
      title = "Fusion Structural Subcategories Distribution Across Cells",
      x_labels = c("Intron retention", "Multi-exon"),
      fill_map = c("Fusion_intron_retention_prop" = "#81eb82", "Fusion_multi_exon_prop" = "#876a91"),
      plot_args = list(override_outline_vars = c("Fusion_multi_exon_prop"), violin_outline_fill = TRUE)
    ),
    list(
      name = "gg_SQANTI_across_Genic",
      columns = c("Genic_mono_exon_prop", "Genic_multi_exon_prop"),
      title = "Genic Structural Subcategories Distribution Across Cells",
      x_labels = c("Mono-exon", "Multi-exon"),
      fill_map = c("Genic_mono_exon_prop" = "#81eb82", "Genic_multi_exon_prop" = "#876a91"),
      plot_args = list(override_outline_vars = c("Genic_multi_exon_prop"), violin_outline_fill = TRUE)
    ),
    list(
      name = "gg_SQANTI_across_Genic_Intron",
      columns = c("Genic_intron_mono_exon_prop", "Genic_intron_multi_exon_prop"),
      title = "Genic Intron Structural Subcategories Distribution Across Cells",
      x_labels = c("Mono-exon", "Multi-exon"),
      fill_map = c("Genic_intron_mono_exon_prop" = "#81eb82", "Genic_intron_multi_exon_prop" = "#876a91"),
      plot_args = list(override_outline_vars = c("Genic_intron_multi_exon_prop"), violin_outline_fill = TRUE)
    ),
    list(
      name = "gg_SQANTI_across_Antisense",
      columns = c("Antisense_mono_exon_prop", "Antisense_multi_exon_prop"),
      title = "Antisense Structural Subcategories Distribution Across Cells",
      x_labels = c("Mono-exon", "Multi-exon"),
      fill_map = c("Antisense_mono_exon_prop" = "#81eb82", "Antisense_multi_exon_prop" = "#876a91"),
      plot_args = list(override_outline_vars = c("Antisense_multi_exon_prop"), violin_outline_fill = TRUE)
    ),
    list(
      name = "gg_SQANTI_across_Intergenic",
      columns = c("Intergenic_mono_exon_prop", "Intergenic_multi_exon_prop"),
      title = "Intergenic Structural Subcategories Distribution Across Cells",
      x_labels = c("Mono-exon", "Multi-exon"),
      fill_map = c("Intergenic_mono_exon_prop" = "#81eb82", "Intergenic_multi_exon_prop" = "#876a91"),
      plot_args = list(override_outline_vars = c("Intergenic_multi_exon_prop"), violin_outline_fill = TRUE)
    )
  )
  invisible(lapply(subcategory_configs, function(cfg) pivot_violin(SQANTI_cell_summary, cfg)))

  ### Splice junctions characterization ###
  #########################################

  pivot_violin(SQANTI_cell_summary, list(
    name = "gg_known_novel_canon",
    columns = c("Known_canonical_junctions_prop", "Known_non_canonical_junctions_prop", "Novel_canonical_junctions_prop", "Novel_non_canonical_junctions_prop"),
    title = "Splice Junctions Distribution Across Cells",
    x_labels = c("Known\nCanonical", "Known\nNon-canonical", "Novel\nCanonical", "Novel\nNon-canonical"),
    y_label = "Junctions, %",
    fill_map = c(
      "Known_canonical_junctions_prop" = "#6BAED6",
      "Known_non_canonical_junctions_prop" = "goldenrod1",
      "Novel_canonical_junctions_prop" = "#78C679",
      "Novel_non_canonical_junctions_prop" = "#FC8D59"
    ),
    plot_args = list(violin_outline_fill = TRUE)
  ))
  ### Good features plots (SR & TSS Validation) ###
  #################################################

  # 1. Combined Good Features Plot (All Counts)
  # all_good_features_map is defined at top level, so the cell filter section and
  # these plots cannot drift apart on a label or a colour.

  # Determine which good feature columns are present
  good_feature_cols_present <- intersect(names(all_good_features_map), colnames(SQANTI_cell_summary))
  good_feature_cols_present <- good_feature_cols_present[sapply(good_feature_cols_present, function(col) any(!is.na(SQANTI_cell_summary[[col]])) && sum(SQANTI_cell_summary[[col]], na.rm = TRUE) > 0)]

  if (length(good_feature_cols_present) > 0) {
    current_good_colors <- sapply(all_good_features_map[good_feature_cols_present], function(x) x$color)
    current_good_labels <- sapply(all_good_features_map[good_feature_cols_present], function(x) x$label)
    names(current_good_colors) <- good_feature_cols_present
    names(current_good_labels) <- good_feature_cols_present

    pivot_violin(SQANTI_cell_summary, list(
      name = "gg_good_feature",
      columns = good_feature_cols_present,
      title = "Validation Features Distribution Across Cells",
      x_labels = current_good_labels,
      y_label = paste(count_label_plural, ", %", sep = ""),
      fill_map = current_good_colors,
      plot_args = list(violin_outline_fill = TRUE)
    ))
  }

  # 2. Per-Category Plots
  # Short Read (SJs) Support
  sr_cat_cols <- cat_cols("_srjunctions_support_prop")
  if (all(sr_cat_cols %in% colnames(SQANTI_cell_summary)) && any(colSums(SQANTI_cell_summary[, sr_cat_cols, drop = FALSE], na.rm = TRUE) > 0)) {
    pivot_violin(SQANTI_cell_summary, list(
      name = "gg_sr_support_by_category",
      columns = sr_cat_cols,
      title = "SJs Validated by Short Reads by Structural Category",
      x_labels = cat_labels_pretty,
      y_label = paste(count_label_plural, ", %", sep = ""),
      fill_map = setNames(rep("#cd4f39", length(sr_cat_cols)), sr_cat_cols),
      plot_args = list(violin_outline_fill = TRUE)
    ))
  }

  # TSS Validation Support
  tss_cat_cols <- cat_cols("_TSS_ratio_validated_prop")
  if (all(tss_cat_cols %in% colnames(SQANTI_cell_summary)) && any(colSums(SQANTI_cell_summary[, tss_cat_cols, drop = FALSE], na.rm = TRUE) > 0)) {
    pivot_violin(SQANTI_cell_summary, list(
      name = "gg_tss_validation_by_category",
      columns = tss_cat_cols,
      title = "TSS Validated by Short Reads by Structural Category",
      x_labels = cat_labels_pretty,
      y_label = paste(count_label_plural, ", %", sep = ""),
      fill_map = setNames(rep("#FFC125", length(tss_cat_cols)), tss_cat_cols),
      plot_args = list(violin_outline_fill = TRUE)
    ))
  }
  ### Bad features plots ###
  ##########################

  bad_specs <- list(
    list(suffix = "_intrapriming_prop", title = "Intrapriming by Structural Category", color = "#78C679", name = "gg_intrapriming_by_category"),
    list(suffix = "_RTS_prop", title = "RT-switching by Structural Category", color = "#FF9933", name = "gg_RTS_by_category"),
    list(suffix = "_noncanon_prop", title = paste(count_label_plural, "with Non-Canonical SJ by Structural Category"), color = "#41B6C4", name = "gg_noncanon_by_category")
  )
  invisible(lapply(bad_specs, function(sp) {
    cols <- cat_cols(sp$suffix)
    pivot_violin(SQANTI_cell_summary, list(
      name = sp$name,
      columns = cols,
      title = sp$title,
      x_labels = cat_labels_pretty,
      y_label = paste(count_label_plural, ", %", sep = ""),
      fill_map = setNames(rep(sp$color, length(cols)), cols),
      plot_args = list(violin_outline_fill = TRUE)
    ))
  }))

  # NMD  (split between categories)
  nmd_cols <- c("FSM_NMD_prop", "ISM_NMD_prop", "NIC_NMD_prop", "NNC_NMD_prop", "Genic_NMD_prop", "Antisense_NMD_prop", "Fusion_NMD_prop", "Intergenic_NMD_prop", "Genic_intron_NMD_prop")
  if (all(nmd_cols %in% colnames(SQANTI_cell_summary))) {
    pivot_violin(SQANTI_cell_summary, list(
      name = "gg_NMD_by_category",
      columns = nmd_cols,
      title = "Nonsense-Mediated Decay by Structural Category",
      x_labels = cat_labels_pretty,
      y_label = paste(count_label_plural, ", %", sep = ""),
      fill_map = setNames(rep("#969696", length(nmd_cols)), nmd_cols),
      plot_args = list(violin_outline_fill = TRUE)
    ))
  }

  ## Bad quality features combined figure
  # Define all possible features, their colors, and labels
  # all_bad_features_map is likewise top-level.

  # Determine which bad feature columns were actually measured. All-zero is kept
  # (0 detected is informative); all-NA is dropped. NMD used to need its own
  # non-zero test because --include_ORF's absence wrote zeros; it now writes NA,
  # so the shared test covers it and a measured all-zero NMD stays visible.
  bad_feature_cols_present <- intersect(names(all_bad_features_map), colnames(SQANTI_cell_summary))
  bad_feature_cols_present <- bad_feature_cols_present[sapply(bad_feature_cols_present, function(col) {
    any(!is.na(SQANTI_cell_summary[[col]]))
  })]

  # Order them as originally intended, if present
  ordered_bad_feature_cols <- c("Intrapriming_prop_in_cell", "RTS_prop_in_cell", "Non_canonical_prop_in_cell", "NMD_prop_in_cell")
  bad_feature_cols_present <- intersect(ordered_bad_feature_cols, bad_feature_cols_present)

  current_colors <- sapply(all_bad_features_map[bad_feature_cols_present], function(x) x$color)
  current_labels <- sapply(all_bad_features_map[bad_feature_cols_present], function(x) x$label)
  # Ensure names are correctly assigned for scales, matching the order in bad_feature_cols_present
  names(current_colors) <- bad_feature_cols_present
  names(current_labels) <- bad_feature_cols_present

  pivot_violin(SQANTI_cell_summary, list(
    name = "gg_bad_feature",
    columns = bad_feature_cols_present,
    title = "Bad Quality Control Attributes Across Cells",
    x_labels = current_labels,
    y_label = paste(count_label_plural, ", %", sep = ""),
    fill_map = current_colors,
    plot_args = list(violin_outline_fill = TRUE)
  ))

  # Good features plots

  good_specs <- list(
    list(cols = cat_cols("_TSSAnnotationSupport"), title = "TSS Annotation Support by Structural Category", color = "#66C2A4", name = "gg_tss_annotation_support", require_all = TRUE),
    list(cols = cat_cols("_CAGE_peak_support_prop"), title = "CAGE Peak Support by Structural Category", color = "#EE6A50", name = "gg_cage_peak_support", require_all = TRUE),
    list(cols = cat_cols("_PolyA_motif_support_prop"), title = "PolyA Support by Structural Category", color = "#78C679", name = "gg_polyA_motif_support", require_all = TRUE),
    list(cols = cat_cols("_canon_prop"), title = "Canonical Junctions by Structural Category", color = "#CC6633", name = "gg_canon_by_category", require_all = TRUE),
    list(cols = cat_cols("_srjunctions_support_prop"), title = "Splice Junctions Support by Structural Category", color = "#cd4f39", name = "gg_sr_support_by_category", require_all = TRUE),
    list(cols = cat_cols("_TSS_ratio_validated_prop"), title = "TSS Support by Structural Category", color = "#ffc125", name = "gg_tss_validation_by_category", require_all = TRUE)
  )
  invisible(lapply(good_specs, function(sp) {
    if (!is.null(sp$require_all) && sp$require_all && !all(sp$cols %in% colnames(SQANTI_cell_summary))) {
      return(NULL)
    }
    # Check if data is not empty (all zeros)
    if (all(sp$cols %in% colnames(SQANTI_cell_summary)) && all(colSums(SQANTI_cell_summary[, sp$cols, drop = FALSE], na.rm = TRUE) == 0)) {
      return(NULL)
    }
    pivot_violin(SQANTI_cell_summary, list(
      name = sp$name,
      columns = sp$cols,
      title = sp$title,
      x_labels = cat_labels_pretty,
      y_label = paste(count_label_plural, ", %", sep = ""),
      fill_map = setNames(rep(sp$color, length(sp$cols)), sp$cols),
      plot_args = list(violin_outline_fill = TRUE)
    ))
  }))

  ## Good quality features combined figure
  # A family is shown when the run measured it, which is now an exact test: the
  # cell summary writes NA for an attribute it never evaluated. "All zero" was the
  # old proxy for that and hid a genuine 0% -- measured-and-absent is a real
  # observation and belongs in the figure.
  measured <- function(col) {
    col %in% colnames(SQANTI_cell_summary) && any(!is.na(SQANTI_cell_summary[[col]]))
  }
  good_feature_cols <- c("TSSAnnotationSupport_prop")

  if (measured("CAGE_peak_support_prop")) {
    good_feature_cols <- c(good_feature_cols, "CAGE_peak_support_prop")
  }
  if (measured("PolyA_motif_support_prop")) {
    good_feature_cols <- c(good_feature_cols, "PolyA_motif_support_prop")
  }
  good_feature_cols <- c(good_feature_cols, "Canonical_prop_in_cell")

  if (measured("srjunctions_support_prop")) {
    good_feature_cols <- c(good_feature_cols, "srjunctions_support_prop")
  }
  if (measured("TSS_ratio_validated_prop")) {
    good_feature_cols <- c(good_feature_cols, "TSS_ratio_validated_prop")
  }

  color_map <- c(
    "TSSAnnotationSupport_prop" = "#66C2A4",
    "CAGE_peak_support_prop" = "#EE6A50",
    "PolyA_motif_support_prop" = "#78C679",
    "Canonical_prop_in_cell" = "#CC6633",
    "srjunctions_support_prop" = "#cd4f39",
    "TSS_ratio_validated_prop" = "#ffc125"
  )
  label_map <- c(
    "TSSAnnotationSupport_prop" = "TSS Annotated",
    "CAGE_peak_support_prop" = "Has Coverage CAGE",
    "PolyA_motif_support_prop" = "Has PolyA Motif",
    "Canonical_prop_in_cell" = "Canonical Junctions",
    "srjunctions_support_prop" = "SJs Support by SRs",
    "TSS_ratio_validated_prop" = "TSS Support by SRs"
  )
  color_map <- color_map[good_feature_cols]
  label_map <- label_map[good_feature_cols]

  pivot_violin(SQANTI_cell_summary, list(
    name = "gg_good_feature",
    columns = good_feature_cols,
    title = "Good Quality Control Attributes Across Cells",
    x_labels = label_map,
    y_label = paste(count_label_plural, ", %", sep = ""),
    fill_map = color_map,
    plot_args = list(violin_outline_fill = TRUE)
  ))

  ### Exon structure across cells by structural category ###
  {
    cat_key_map <- structural_category_map
    all_cats <- structural_category_levels
    x_labels_pretty <- cat_labels_pretty

    fill_map_cat <- cat_fill_map

    # Build per-cell classification with FL-weighted count for ALL exon structure plots.
    # In isoforms mode: explode comma-separated CB/FL so each row = (isoform, cell, count=FL).
    # This means all exon metrics reflect actual expression levels, not just unique isoform counts.
    if (mode == "isoforms" && "FL" %in% colnames(Classification_file) &&
        "CB" %in% colnames(Classification_file)) {
      cls_valid <- Classification_file %>%
        filter(!is.na(CB), CB != "", CB != "unassigned") %>%
        mutate(CB_raw = as.character(CB), FL_raw = as.character(FL)) %>%
        tidyr::separate_rows(CB_raw, FL_raw, sep = ",") %>%
        mutate(CB    = trimws(CB_raw),
               count = suppressWarnings(as.numeric(trimws(FL_raw)))) %>%
        filter(CB != "", CB != "unassigned", !is.na(count), count > 0) %>%
        mutate(cat_key = unname(cat_key_map[structural_category])) %>%
        filter(!is.na(cat_key))
    } else {
      cls_valid <- Classification_file %>%
        dplyr::filter(!is.na(CB) & CB != "" & CB != "unassigned") %>%
        mutate(cat_key = unname(cat_key_map[structural_category]),
               count   = 1) %>%
        filter(!is.na(cat_key))
    }

    # 1) FL-weighted mean exons per cell per category
    exons_mean_by_cell <- cls_valid %>%
      group_by(CB, cat_key) %>%
      summarise(
        mean_exons = sum(as.numeric(exons) * count, na.rm = TRUE) / sum(count, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      tidyr::complete(CB, cat_key = all_cats, fill = list(mean_exons = NA_real_))

    df_exon_mean_long <- data.frame(
      Variable = factor(exons_mean_by_cell$cat_key, levels = all_cats),
      Value = exons_mean_by_cell$mean_exons
    )

    gg_exon_mean_by_category <<- build_violin_plot(
      df_long = df_exon_mean_long,
      title = paste("Mean Exons per", count_label, "by Structural Category Across Cells"),
      x_labels = x_labels_pretty,
      fill_map = fill_map_cat,
      y_label = paste("Exons per", count_label),
      legend = FALSE,
      violin_alpha = 0.7,
      box_alpha = 0.3,
      box_width = 0.05,
      x_tickangle = 45,
      violin_outline_fill = TRUE,
      box_outline_default = "grey20",
      override_outline_vars = c("Genic"),
      adjust = 1
    )

    # 2) Percent mono-exonic reads per cell and category (FL-weighted in isoforms mode)
    exons_bin_by_cell <- cls_valid %>%
      mutate(is_mono = as.numeric(exons) == 1) %>%
      group_by(CB, cat_key) %>%
      summarise(total = sum(count, na.rm = TRUE),
                mono  = sum(count[is_mono], na.rm = TRUE), .groups = "drop") %>%
      mutate(perc_mono = ifelse(total > 0, 100 * mono / total, NA_real_)) %>%
      tidyr::complete(CB, cat_key = all_cats)

    df_exon_mono_long <- data.frame(
      Variable = factor(exons_bin_by_cell$cat_key, levels = all_cats),
      Value = exons_bin_by_cell$perc_mono
    )

    gg_exon_mono_by_category <<- build_violin_plot(
      df_long = df_exon_mono_long,
      title = paste("Mono-exonic", count_label_plural, "by Structural Category Across Cells"),
      x_labels = x_labels_pretty,
      fill_map = fill_map_cat,
      y_label = paste(count_label_plural, ", %", sep = ""),
      legend = FALSE,
      ylim = c(0, 100),
      violin_alpha = 0.7,
      box_alpha = 0.3,
      box_width = 0.05,
      x_tickangle = 45,
      violin_outline_fill = TRUE,
      box_outline_default = "grey20",
      override_outline_vars = c("Genic")
    )

    # 3) Exon count profile per category across cells (median + IQR)
    K <- 20
    min_reads <- 5
    gg_exon_profile_by_category <<- list()
    for (ck in all_cats) {
      cat_df <- cls_valid %>%
        mutate(cat_key = unname(cat_key_map[structural_category])) %>%
        dplyr::filter(cat_key == ck)
      if (nrow(cat_df) == 0) next
      # Cells with at least min_reads (FL-weighted) in this category
      cells_ok <- cat_df %>%
        group_by(CB) %>%
        summarise(total = sum(count, na.rm = TRUE), .groups = "drop") %>%
        filter(total >= min_reads) %>%
        pull(CB)
      if (length(cells_ok) == 0) {
        cells_ok <- unique(cat_df$CB)
      }
      cat_df2 <- cat_df %>%
        filter(CB %in% cells_ok) %>%
        mutate(exons_n = pmin(as.numeric(exons), K))
      # Per-cell PMF (FL-weighted: sum of FL counts in each exon bin)
      pmf <- cat_df2 %>%
        group_by(CB, exons_n) %>%
        summarise(n = sum(count, na.rm = TRUE), .groups = "drop") %>%
        group_by(CB) %>%
        # Elementwise recycling of the scalar sum(n) -- see the note above.
        mutate(perc = 100 * n / sum(n)) %>%
        ungroup() %>%
        tidyr::complete(CB, exons_n = seq_len(K), fill = list(n = 0, perc = 0))
      # Aggregate across cells
      prof <- pmf %>%
        group_by(exons_n) %>%
        summarise(
          mean = base::mean(perc, na.rm = TRUE),
          median = stats::median(perc, na.rm = TRUE),
          q1 = stats::quantile(perc, 0.25, na.rm = TRUE, type = 7),
          q3 = stats::quantile(perc, 0.75, na.rm = TRUE, type = 7),
          .groups = "drop"
        ) %>%
        rename(k = exons_n)
      pretty_name <- switch(ck,
        FSM = "FSM",
        ISM = "ISM",
        NIC = "NIC",
        NNC = "NNC",
        Genic = "Genic Genomic",
        Antisense = "Antisense",
        Fusion = "Fusion",
        Intergenic = "Intergenic",
        Genic_intron = "Genic Intron",
        ck
      )
      gg_exon_profile_by_category[[pretty_name]] <<- build_exon_profile_plot(
        df_prof = prof, title = paste0("Exon Count Profile in ", pretty_name, " Across Cells"),
        line_color = fill_map_cat[ck], k_max = K, y_label = paste(count_label_plural, ", %", sep = ""), n_cells = length(unique(cells_ok))
      )
    }
  }

  ### Presets ###
  ###############

  # t1 <- ttheme_default(core=list(core = list(fg_params = list(cex = 0.6)),
  #                                colhead = list(fg_params = list(cex = 0.7))))

  # Build SJ per-type/per-category plots and the all-canonical grouped plot for HTML (and reuse for PDF)
  # This block creates plot objects regardless of generate_pdf so the Rmd can render them.
  {
    all_cats <- structural_category_levels
    x_labels_full <- cat_labels_pretty

    # Per-cell, per-category junction-type percentages now come straight from the cell
    # summary (see build_junc_cat_long); no per-report re-explosion of the junctions +
    # classification tables.
    junc_summ_html <- build_junc_cat_long(SQANTI_cell_summary)

    make_df_long_html <- function(col_name) {
      data.frame(Variable = factor(junc_summ_html$cat_key, levels = all_cats), Value = junc_summ_html[[col_name]])
    }

    fill_map_cat <- cat_fill_map

    gg_known_canon_by_category <<- build_violin_plot(
      df_long = make_df_long_html("KnownCanonicalPerc"),
      title = "",
      x_labels = x_labels_full,
      fill_map = fill_map_cat,
      y_label = "Known Canonical Junctions, %",
      legend = FALSE,
      override_outline_vars = c("Genic"),
      violin_alpha = 0.7,
      box_alpha = 0.3,
      box_width = 0.05,
      x_tickangle = 45,
      violin_outline_fill = TRUE,
      box_outline_default = "grey20",
      ylim = c(0, 100)
    )

    gg_known_noncanon_by_category <<- build_violin_plot(
      df_long = make_df_long_html("KnownNonCanonicalPerc"),
      title = "",
      x_labels = x_labels_full,
      fill_map = fill_map_cat,
      y_label = "Known Non-canonical Junctions, %",
      legend = FALSE,
      override_outline_vars = c("Genic"),
      violin_alpha = 0.7,
      box_alpha = 0.3,
      box_width = 0.05,
      x_tickangle = 45,
      violin_outline_fill = TRUE,
      box_outline_default = "grey20",
      ylim = c(0, 100)
    )

    gg_novel_canon_by_category <<- build_violin_plot(
      df_long = make_df_long_html("NovelCanonicalPerc"),
      title = "",
      x_labels = x_labels_full,
      fill_map = fill_map_cat,
      y_label = "Novel Canonical Junctions, %",
      legend = FALSE,
      override_outline_vars = c("Genic"),
      violin_alpha = 0.7,
      box_alpha = 0.3,
      box_width = 0.05,
      x_tickangle = 45,
      violin_outline_fill = TRUE,
      box_outline_default = "grey20",
      ylim = c(0, 100)
    )

    gg_novel_noncanon_by_category <<- build_violin_plot(
      df_long = make_df_long_html("NovelNonCanonicalPerc"),
      title = "",
      x_labels = x_labels_full,
      fill_map = fill_map_cat,
      y_label = "Novel Non-canonical Junctions, %",
      legend = FALSE,
      override_outline_vars = c("Genic"),
      violin_alpha = 0.7,
      box_alpha = 0.3,
      box_width = 0.05,
      x_tickangle = 45,
      violin_outline_fill = TRUE,
      box_outline_default = "grey20",
      ylim = c(0, 100)
    )

    # Stack the four SJ type-by-category plots into one figure
    tick_angle_val <- 45

    p_known_canon_by_category <- build_violin_plot(
      df_long = make_df_long_html("KnownCanonicalPerc"),
      title = "",
      x_labels = x_labels_full,
      fill_map = fill_map_cat,
      y_label = "Known Canonical\nJunctions, %",
      legend = FALSE,
      override_outline_vars = c("Genic"),
      violin_alpha = 0.7,
      box_alpha = 0.3,
      box_width = 0.05,
      x_tickangle = 45,
      violin_outline_fill = TRUE,
      box_outline_default = "grey20",
      ylim = c(0, 100)
    )

    p_known_noncanon_by_category <- build_violin_plot(
      df_long = make_df_long_html("KnownNonCanonicalPerc"),
      title = "",
      x_labels = x_labels_full,
      fill_map = fill_map_cat,
      y_label = "Known Non-canonical\nJunctions, %",
      legend = FALSE,
      override_outline_vars = c("Genic"),
      violin_alpha = 0.7,
      box_alpha = 0.3,
      box_width = 0.05,
      x_tickangle = 45,
      violin_outline_fill = TRUE,
      box_outline_default = "grey20",
      ylim = c(0, 100)
    )

    p_novel_canon_by_category <- build_violin_plot(
      df_long = make_df_long_html("NovelCanonicalPerc"),
      title = "",
      x_labels = x_labels_full,
      fill_map = fill_map_cat,
      y_label = "Novel Canonical\nJunctions, %",
      legend = FALSE,
      override_outline_vars = c("Genic"),
      violin_alpha = 0.7,
      box_alpha = 0.3,
      box_width = 0.05,
      x_tickangle = 45,
      violin_outline_fill = TRUE,
      box_outline_default = "grey20",
      ylim = c(0, 100)
    )

    p_novel_noncanon_by_category <- build_violin_plot(
      df_long = make_df_long_html("NovelNonCanonicalPerc"),
      title = "",
      x_labels = x_labels_full,
      fill_map = fill_map_cat,
      y_label = "Novel Non-canonical\nJunctions, %",
      legend = FALSE,
      override_outline_vars = c("Genic"),
      violin_alpha = 0.7,
      box_alpha = 0.3,
      box_width = 0.05,
      x_tickangle = 45,
      violin_outline_fill = TRUE,
      box_outline_default = "grey20",
      ylim = c(0, 100)
    )

    # Stack the four SJ type-by-category plots into one static figure using gridExtra
    # Remove x-axis labels/titles for top 3 plots to mimic shared axis
    p1 <- p_known_canon_by_category + theme(axis.text.x = element_blank(), axis.title.x = element_blank(), axis.ticks.x = element_blank(), axis.title.y = element_text(size = 14))
    p2 <- p_known_noncanon_by_category + theme(axis.text.x = element_blank(), axis.title.x = element_blank(), axis.ticks.x = element_blank(), axis.title.y = element_text(size = 14))
    p3 <- p_novel_canon_by_category + theme(axis.text.x = element_blank(), axis.title.x = element_blank(), axis.ticks.x = element_blank(), axis.title.y = element_text(size = 14))
    p4 <- p_novel_noncanon_by_category + theme(axis.title.y = element_text(size = 14))

    gg_sj_type_by_category_stack <<- gridExtra::arrangeGrob(
      p1, p2, p3, p4,
      ncol = 1,
      heights = unit(c(1, 1, 1, 1.25), "null"),
      top = textGrob("Splice Junctions Distribution by Structural Category Across Cells", gp = gpar(fontsize = 16, fontface = "bold"))
    )
  }

  # RT-switching by splice junction type across cells (all and unique junctions),
  # sourced from cell-summary columns (see cell_metrics.py) instead of re-exploding
  # junctions x cells here. The all-junction plot is 100 * RTS_<SJtype>_junctions
  # over the <SJtype>_junctions totals; the unique plot is
  # 100 * RTS_unique_<SJtype>_junctions over unique_<SJtype>_junctions. Percentage is
  # NA when a cell has no junctions of a type, so that (cell, type) drops out of the
  # violin. The metrics module emits these columns only when the junctions file
  # carried the needed inputs (RTS flag; RTS flag + genomic coords for the unique
  # plot), so column presence is the signal to draw each plot.
  sj_levels <- c("known_canonical", "known_non_canonical", "novel_canonical", "novel_non_canonical")
  sj_labels <- c("Known\nCanonical", "Known\nNon-canonical", "Novel\nCanonical", "Novel\nNon-canonical")
  sj_fill_map <- c(
    known_canonical = "#6BAED6",
    known_non_canonical = "goldenrod1",
    novel_canonical = "#78C679",
    novel_non_canonical = "#FC8D59"
  )
  sj_colbase <- c(
    known_canonical     = "Known_canonical_junctions",
    known_non_canonical = "Known_non_canonical_junctions",
    novel_canonical     = "Novel_canonical_junctions",
    novel_non_canonical = "Novel_non_canonical_junctions"
  )

  build_rts_sjtype_long <- function(summ, num_cols, den_cols) {
    n <- nrow(summ)
    getcol <- function(cn) if (cn %in% names(summ)) suppressWarnings(as.numeric(summ[[cn]])) else rep(NA_real_, n)
    parts <- lapply(sj_levels, function(sj) {
      num <- getcol(num_cols[[sj]])
      den <- getcol(den_cols[[sj]])
      data.frame(
        Variable = sj,
        Value = ifelse(!is.na(den) & den > 0, 100 * num / den, NA_real_),
        stringsAsFactors = FALSE
      )
    })
    out <- do.call(rbind, parts)
    out$Variable <- factor(out$Variable, levels = sj_levels)
    out
  }

  # All junctions: numerators RTS_<SJtype>_junctions over the existing totals.
  num_all <- setNames(paste0("RTS_", sj_colbase), names(sj_colbase))
  if (all(num_all %in% colnames(SQANTI_cell_summary))) {
    gg_rts_all_by_sjtype <<- build_violin_plot(
      df_long = build_rts_sjtype_long(SQANTI_cell_summary, num_all, sj_colbase),
      title = "RT-switching All Junctions by Splice Junction Type Across Cells",
      x_labels = sj_labels,
      fill_map = sj_fill_map,
      y_label = "Junctions, %",
      legend = FALSE,
      ylim = c(0, 100),
      violin_alpha = 0.7,
      box_alpha = 0.3,
      box_width = 0.05,
      x_tickangle = 45,
      violin_outline_fill = TRUE,
      box_outline_default = "grey20"
    )
  } else {
    message("RT-switching All Junctions plot skipped: RTS junction columns not in cell summary.")
  }

  # Unique junctions: distinct-intron numerators/denominators from the cell summary.
  num_uniq <- setNames(paste0("RTS_unique_", sj_colbase), names(sj_colbase))
  den_uniq <- setNames(paste0("unique_", sj_colbase), names(sj_colbase))
  if (all(den_uniq %in% colnames(SQANTI_cell_summary))) {
    gg_rts_unique_by_sjtype <<- build_violin_plot(
      df_long = build_rts_sjtype_long(SQANTI_cell_summary, num_uniq, den_uniq),
      title = "RT-switching Unique Junctions by Splice Junction Type Across Cells",
      x_labels = sj_labels,
      fill_map = sj_fill_map,
      y_label = "Junctions, %",
      legend = FALSE,
      ylim = c(0, 100),
      violin_alpha = 0.7,
      box_alpha = 0.3,
      box_width = 0.05,
      x_tickangle = 45,
      violin_outline_fill = TRUE,
      box_outline_default = "grey20"
    )
  } else {
    message("RT-switching Unique Junctions plot skipped: unique junction columns not in cell summary.")
  }

  # Create grouped violins for % reads with all canonical junctions by structural category (HTML)
  if (!exists("gg_allcanon_by_category")) {
    # Build cls2: FL-exploded in isoforms mode so sum(count) = transcript counts
    status_map <- function(x) {
      xch <- tolower(as.character(x))
      ifelse(xch %in% c("true", "canonical", "yes"), "True",
        ifelse(xch %in% c("false", "non_canonical", "no"), "False",
          ifelse(is.logical(x) && x, "True",
            ifelse(is.logical(x) && !x, "False", NA_character_)
          )
        )
      )
    }
    if (mode == "isoforms" && "FL" %in% colnames(Classification_file) &&
        "CB" %in% colnames(Classification_file)) {
      cls2 <- Classification_file %>%
        dplyr::filter(!is.na(CB) & CB != "" & CB != "unassigned") %>%
        mutate(
          CB = strsplit(as.character(CB), ","),
          FL = strsplit(as.character(FL), ",")
        ) %>%
        tidyr::unnest(c(CB, FL)) %>%
        mutate(
          CB    = trimws(CB),
          count = suppressWarnings(as.numeric(trimws(FL)))
        ) %>%
        mutate(count = ifelse(is.na(count) | !is.finite(count), 1, count)) %>%
        dplyr::filter(!is.na(CB) & CB != "")
    } else {
      cls2 <- Classification_file %>%
        dplyr::filter(!is.na(CB) & CB != "" & CB != "unassigned") %>%
        mutate(count = 1)
    }
    cls2 <- cls2 %>% mutate(allcanon_status = status_map(all_canonical))

    cat_key_map    <- structural_category_map
    all_cats       <- structural_category_levels
    bin_pretty_map <- c(FSM = "FSM", ISM = "ISM", NIC = "NIC", NNC = "NNC",
                        Genic = "Genic Genomic", Antisense = "Antisense",
                        Fusion = "Fusion", Intergenic = "Intergenic",
                        Genic_intron = "Genic Intron")
    pretty_levels  <- c("FSM", "ISM", "NIC", "NNC", "Genic Genomic",
                        "Antisense", "Fusion", "Intergenic", "Genic Intron")

    df_allcanon <- cls2 %>%
      mutate(cat_key = unname(cat_key_map[structural_category])) %>%
      filter(!is.na(cat_key), !is.na(allcanon_status)) %>%
      group_by(CB, cat_key, allcanon_status) %>%
      summarise(n = sum(count, na.rm = TRUE), .groups = "drop") %>%
      group_by(CB, cat_key) %>%
      mutate(perc = 100 * n / sum(n)) %>%
      ungroup() %>%
      tidyr::complete(CB, cat_key = all_cats, allcanon_status = c("True", "False"), fill = list(n = 0, perc = 0))

    if (nrow(df_allcanon) > 0) {
      df_allcanon$allcanon_status <- factor(df_allcanon$allcanon_status, levels = c("True", "False"))
      cols_tf <- c("True" = "#6baed6", "False" = "#ffc125")
      gg_allcanon_by_category <<- build_grouped_violin_plot(
        df = df_allcanon %>% transmute(bin = unname(bin_pretty_map[as.character(cat_key)]), group = as.character(allcanon_status), value = perc),
        bin_levels = pretty_levels,
        group_levels = c("True", "False"),
        title = paste(count_label_plural, "with All Canonical Junctions Distribution by Structural Category Across Cells"),
        fill_map = cols_tf,
        legend_labels = c("True" = "True", "False" = "False"),
        y_label = paste(count_label_plural, ", %", sep = ""),
        ylim = c(0, 100),
        violin_alpha = 0.7,
        box_alpha = 0.3,
        box_width = 0.08,
        x_tickangle = 45,
        dodge_width = 0.8
      )
    }
  }

  # Coding / Non-Coding / NMD Plots
  if (exists("SQANTI_cell_summary")) {
    # Check if Coding columns exist
    # Coding: ends with "_coding_prop" but NOT "_non_coding_prop"
    all_coding_like <- grep("_coding_prop$", colnames(SQANTI_cell_summary), value = TRUE)
    non_coding_cols <- grep("_non_coding_prop$", colnames(SQANTI_cell_summary), value = TRUE)
    coding_cols <- setdiff(all_coding_like, non_coding_cols)

    # NMD
    if ("NMD_prop_in_cell" %in% colnames(SQANTI_cell_summary)) {
      nmd_cat_cols <- grep(".*_NMD_prop$", colnames(SQANTI_cell_summary), value = TRUE)
      if (length(nmd_cat_cols) > 0) {
        df_nmd <- SQANTI_cell_summary %>%
          select(CB, all_of(nmd_cat_cols)) %>%
          pivot_longer(cols = all_of(nmd_cat_cols), names_to = "Variable", values_to = "Value") %>%
          mutate(
            Variable = gsub("_NMD_prop$", "", Variable)
          )

        # Helper to map tag to pretty label
        tag_to_pretty <- function(tag) {
          case_map <- c(
            "FSM" = "FSM", "ISM" = "ISM", "NIC" = "NIC", "NNC" = "NNC",
            "genic" = "Genic Genomic", "antisense" = "Antisense", "fusion" = "Fusion",
            "intergenic" = "Intergenic", "genic_intron" = "Genic Intron"
          )
          if (tag %in% names(case_map)) {
            return(case_map[[tag]])
          }
          return(tag)
        }

        df_nmd$PrettyVar <- sapply(df_nmd$Variable, tag_to_pretty)

        # Filter to all known categories (including non-canonical)
        all_nmd_vars <- c("FSM", "ISM", "NIC", "NNC", "genic", "antisense", "fusion", "intergenic", "genic_intron")
        df_nmd <- df_nmd %>% filter(Variable %in% all_nmd_vars)

        # Factor levels
        nmd_levels <- c("FSM", "ISM", "NIC", "NNC", "Genic Genomic", "Antisense", "Fusion", "Intergenic", "Genic Intron")
        df_nmd$PrettyVar <- factor(df_nmd$PrettyVar, levels = nmd_levels)

        # Use grey color for all NMD plots
        nmd_fill_map <- setNames(rep("#969696", length(nmd_levels)), nmd_levels)

        gg_nmd_by_category <<- build_violin_plot(
          df_long = data.frame(Variable = df_nmd$PrettyVar, Value = df_nmd$Value),
          title = paste("Predicted NMD", count_label_plural, "Distribution by Structural Category Across Cells"),
          x_labels = levels(df_nmd$PrettyVar),
          fill_map = nmd_fill_map,
          y_label = paste(count_label_plural, ", %", sep = ""),
          legend = FALSE,
          override_outline_vars = character(0),
          violin_alpha = 0.7,
          box_alpha = 0.3,
          box_width = 0.05,
          x_tickangle = 45,
          violin_outline_fill = TRUE,
          box_outline_default = "grey20",
          ylim = c(0, 100)
        )
      }
    }
  }

  ### Generate PDF report ###
  ###########################

  if (generate_pdf) {
    pdf(file.path(paste0(report_output, ".pdf")), paper = "a4r", width = 14, height = 11, useDingbats = FALSE)
    # Cover page
    grid.newpage()
    title_text <- if (mode == "isoforms") "SQANTI-single cell\nisoforms report" else "SQANTI-single cell\nreads report"
    cover <- textGrob(title_text,
      gp = gpar(fontface = "italic", fontsize = 40, col = "orangered")
    )
    grid.draw(cover)
    # Overview tables
    s <- textGrob("Overview", gp = gpar(fontface = "italic", fontsize = 30), vjust = 0)
    grid.arrange(s)

    # Calculate bulk-level stats
    if (mode == "isoforms") {
      total_reads_count <- sum(Classification_file$count, na.rm = TRUE)
      unique_isoforms <- nrow(Classification_file)
    } else {
      total_reads_count <- nrow(Classification_file)
    }
    unique_genes <- length(unique(Classification_file$associated_gene))
    if (mode == "isoforms") {
      unique_junctions <- 0
    } else {
      unique_junctions <- length(unique(Classification_file$jxn_string))
    }

    annotated_genes <- length(unique(Classification_file$associated_gene[!grepl("^novel", Classification_file$associated_gene)]))
    novel_genes <- length(unique(Classification_file$associated_gene[grepl("^novel", Classification_file$associated_gene)]))
    gene_class_table <- data.frame(
      Category = c("Annotated Genes", "Novel Genes"),
      `Genes, count` = c(annotated_genes, novel_genes),
      `Genes, percent` = c(
        round(100 * annotated_genes / unique_genes, 1),
        round(100 * novel_genes / unique_genes, 1)
      ),
      check.names = FALSE
    )

    # Read Classification table (counts per structural category)
    read_cat_levels <- c(
      "full-splice_match", "incomplete-splice_match", "novel_in_catalog", "novel_not_in_catalog",
      "genic", "antisense", "fusion", "intergenic", "genic_intron"
    )
    read_cat_names <- c(
      "FSM", "ISM", "NIC", "NNC",
      "Genic Genomic", "Antisense", "Fusion", "Intergenic", "Genic Intron"
    )

    if (mode == "isoforms") {
      read_class_table <- aggregate(Classification_file$count, by = list(Category = factor(Classification_file$structural_category, levels = read_cat_levels)), FUN = sum, na.rm = TRUE)
      colnames(read_class_table) <- c("Category", count_axis_label)
      # Ensure all levels are present
      read_class_temp <- data.frame(Category = read_cat_levels)
      read_class_table <- merge(read_class_temp, read_class_table, by = "Category", all.x = TRUE)
      read_class_table <- read_class_table[match(read_cat_levels, read_class_table$Category), ]
      read_class_table[is.na(read_class_table)] <- 0
    } else {
      read_class_table <- as.data.frame(table(factor(Classification_file$structural_category, levels = read_cat_levels)))
      colnames(read_class_table) <- c("Category", count_axis_label)
    }
    read_class_table$Category <- read_cat_names
    read_class_table[[paste0(count_label_plural, ", percent")]] <- round(100 * read_class_table[[count_axis_label]] / sum(read_class_table[[count_axis_label]]), 1)

    # Splice Junction Classification table
    Junctions$junction_type <- paste(Junctions$junction_category, Junctions$canonical, sep = "_")

    sj_types <- c("known_canonical", "known_non_canonical", "novel_canonical", "novel_non_canonical")
    if (mode == "isoforms") {
      sj_counts <- sapply(sj_types, function(type) sum(Junctions$count[Junctions$junction_type == type], na.rm = TRUE))
    } else {
      sj_counts <- sapply(sj_types, function(type) sum(Junctions$junction_type == type, na.rm = TRUE))
    }

    # Handle case where there are no junctions
    total_junctions <- sum(sj_counts, na.rm = TRUE)
    sj_perc <- if (total_junctions > 0) {
      round(100 * sj_counts / total_junctions, 2)
    } else {
      rep(0, length(sj_counts))
    }

    SJ_class_table <- data.frame(
      Category = c("Known canonical", "Known Non-canonical", "Novel canonical", "Novel Non-canonical"),
      `SJs, count` = sj_counts,
      `SJs, percent` = sj_perc,
      check.names = FALSE
    )
    rownames(SJ_class_table) <- NULL

    big_table_theme <- ttheme_default(
      core = list(fg_params = list(cex = 1.1)),
      colhead = list(fg_params = list(cex = 1.1, fontface = "bold"))
    )

    title_genes <- textGrob("Gene Classification", gp = gpar(fontface = "italic", fontsize = 20), vjust = -3)
    title_reads <- textGrob(paste(entity_label, "Classification"), gp = gpar(fontface = "italic", fontsize = 20), vjust = -7.7)
    title_sj <- textGrob("Splice Junction Classification", gp = gpar(fontface = "italic", fontsize = 20), vjust = -4.3)

    table_genes <- tableGrob(format_table_numbers(gene_class_table), rows = NULL, theme = big_table_theme)
    table_reads <- tableGrob(format_table_numbers(read_class_table), rows = NULL, theme = big_table_theme)
    table_sj <- tableGrob(format_table_numbers(SJ_class_table), rows = NULL, theme = big_table_theme)

    if (mode == "isoforms") {
      unique_counts_text <- sprintf(
        "Number of %s: %s\nIsoforms: %s\nUnique Genes: %s",
        count_label_plural,
        format(total_reads_count, big.mark = ","),
        format(unique_isoforms, big.mark = ","),
        format(unique_genes, big.mark = ",")
      )
    } else if (unique_junctions > 0) {
      unique_counts_text <- sprintf(
        "Number of %s: %s\nUnique Genes: %s\nUnique Junction Chains: %s",
        count_label_plural,
        format(total_reads_count, big.mark = ","),
        format(unique_genes, big.mark = ","),
        format(unique_junctions, big.mark = ",")
      )
    } else {
      unique_counts_text <- sprintf(
        "Number of %s: %s\nUnique Genes: %s",
        count_label_plural,
        format(total_reads_count, big.mark = ","),
        format(unique_genes, big.mark = ",")
      )
    }
    unique_counts_grob <- textGrob(
      unique_counts_text,
      gp = gpar(fontface = "italic", fontsize = 28), vjust = 0, hjust = 0.5
    )

    # Create gTree objects to overlay titles and tables
    gt_genes <- gTree(children = gList(table_genes, title_genes))
    gt_reads <- gTree(children = gList(table_reads, title_reads))
    gt_sj <- gTree(children = gList(table_sj, title_sj))

    # Arrange left column: Gene Classification + Splice Junction Classification
    left_col <- arrangeGrob(
      gt_genes,
      gt_sj,
      ncol = 1,
      heights = c(0.2, 0.4)
    )

    # Arrange right column: Read Classification
    right_col <- arrangeGrob(
      gt_reads,
      ncol = 1
    )

    # Final page layout
    grid.arrange(
      unique_counts_grob,
      arrangeGrob(left_col, right_col, ncol = 2, widths = c(1.3, 1.3)),
      nrow = 2,
      heights = c(0.8, 1)
    )

    # Single cell tables
    s <- textGrob("Cell summary", gp = gpar(fontface = "italic", fontsize = 30), vjust = 0)
    grid.arrange(s)

    # Number of cells
    num_cells <- nrow(SQANTI_cell_summary)
    num_cells_grob <- textGrob(
      paste("Unique Cell Barcodes:", format(num_cells, big.mark = ",")),
      gp = gpar(fontface = "italic", fontsize = 28), vjust = 0.5, hjust = 0.5
    )

    # 1. Unique Genes / Junction Chains / Isoforms summary table.
    # Rows are built for every mode and the mode-specific ones dropped below, so the
    # stats must tolerate a column that does not exist in this mode: `$missing` is NULL,
    # and median(NULL) returns NULL, which c() would silently DROP from the named vector
    # (leaving 5 slots, not 6) while min/max(NULL) return +/-Inf.
    cell_stats <- function(x) {
      if (is.null(x) || !is.numeric(x) || all(is.na(x))) {
        return(c(Mean = NA_real_, Median = NA_real_, Min = NA_real_,
                 Max = NA_real_, IQR = NA_real_, SD = NA_real_))
      }
      c(Mean = mean(x, na.rm = TRUE), Median = median(x, na.rm = TRUE),
        Min = min(x, na.rm = TRUE), Max = max(x, na.rm = TRUE),
        IQR = IQR(x, na.rm = TRUE), SD = sd(x, na.rm = TRUE))
    }
    unique_genes_stats <- cell_stats(SQANTI_cell_summary$Genes_in_cell)
    unique_junctions_stats <- cell_stats(SQANTI_cell_summary$UJCs_in_cell)
    unique_isoforms_stats <- cell_stats(SQANTI_cell_summary$Isoforms_in_cell)
    reads_stats <- cell_stats(SQANTI_cell_summary[[count_col]])
    umis_stats <- cell_stats(SQANTI_cell_summary$UMIs_in_cell)
    stat_rows <- list(
      reads_stats, umis_stats, unique_genes_stats,
      unique_junctions_stats, unique_isoforms_stats
    )
    pick <- function(stat) vapply(stat_rows, function(s) unname(s[[stat]]), numeric(1))
    summary_table1 <- data.frame(
      Feature = c(paste(count_label_plural, "in cell"), "UMIs in cell", "Unique Genes",
                  "Unique Junction Chains", "Isoforms"),
      Mean = pick("Mean"), Median = pick("Median"), Min = pick("Min"),
      Max = pick("Max"), IQR = pick("IQR"), SD = pick("SD")
    )
    # Drop the rows whose source column this mode does not produce: UJCs/UMIs are
    # reads-only, Isoforms_in_cell is isoforms-only.
    if (mode == "isoforms" || !("UJCs_in_cell" %in% names(SQANTI_cell_summary)) || all(is.na(SQANTI_cell_summary$UJCs_in_cell)) || max(SQANTI_cell_summary$UJCs_in_cell, na.rm = TRUE) == 0) {
      summary_table1 <- summary_table1[!(summary_table1$Feature %in% c("Unique Junction Chains", "UMIs in cell")), , drop = FALSE]
    }
    if (mode != "isoforms" || !("Isoforms_in_cell" %in% names(SQANTI_cell_summary)) || all(is.na(SQANTI_cell_summary$Isoforms_in_cell)) || max(SQANTI_cell_summary$Isoforms_in_cell, na.rm = TRUE) == 0) {
      summary_table1 <- summary_table1[summary_table1$Feature != "Isoforms", , drop = FALSE]
    }
    summary_table1[, 2:7] <- round(summary_table1[, 2:7], 3)
    table_summary1 <- tableGrob(format_table_numbers(summary_table1), rows = NULL, theme = big_table_theme)
    gt_summary1 <- gTree(children = gList(table_summary1))

    # 2. Gene Classification summary table (across all cells)
    gene_class_stats <- data.frame(
      Category = c("Annotated Genes", "Novel Genes"),
      Mean = c(mean(SQANTI_cell_summary$Annotated_genes, na.rm = TRUE), mean(SQANTI_cell_summary$Novel_genes, na.rm = TRUE)),
      Median = c(median(SQANTI_cell_summary$Annotated_genes, na.rm = TRUE), median(SQANTI_cell_summary$Novel_genes, na.rm = TRUE)),
      Min = c(min(SQANTI_cell_summary$Annotated_genes, na.rm = TRUE), min(SQANTI_cell_summary$Novel_genes, na.rm = TRUE)),
      Max = c(max(SQANTI_cell_summary$Annotated_genes, na.rm = TRUE), max(SQANTI_cell_summary$Novel_genes, na.rm = TRUE)),
      SD = c(sd(SQANTI_cell_summary$Annotated_genes, na.rm = TRUE), sd(SQANTI_cell_summary$Novel_genes, na.rm = TRUE))
    )
    gene_class_stats[, 2:6] <- round(gene_class_stats[, 2:6], 3)
    table_gene_class_stats <- tableGrob(format_table_numbers(gene_class_stats), rows = NULL, theme = big_table_theme)
    title_gene_class_stats <- textGrob("Gene Classification (per cell)", gp = gpar(fontface = "italic", fontsize = 22), vjust = -2.9)
    gt_gene_class_stats <- gTree(children = gList(table_gene_class_stats, title_gene_class_stats))

    # 3. Splice Junction Classification summary table (across all cells)
    junction_proportions_per_cell <- sj_props_per_cell(SQANTI_cell_summary)
    gt_sj_stats <- nullGrob()
    if (!is.null(junction_proportions_per_cell)) {
      sj_stats <- junction_proportions_per_cell %>%
        select(-CB, -total) %>%
        summarise(
          across(
            everything(),
            list(
              Mean = ~ mean(.x, na.rm = TRUE),
              Median = ~ median(.x, na.rm = TRUE),
              Min = ~ min(.x, na.rm = TRUE),
              Max = ~ max(.x, na.rm = TRUE),
              SD = ~ sd(.x, na.rm = TRUE)
            )
          )
        )

      # Reshape the data for display
      sj_stats_df <- sj_stats %>%
        pivot_longer(
          cols = everything(),
          names_to = c("Category", ".value"),
          names_pattern = "(.+)_(Mean|Median|Min|Max|SD)$"
        ) %>%
        mutate(Category = gsub("_", " ", Category))

      # Ensure we have the expected number of columns before subsetting
      if (ncol(sj_stats_df) >= 6) {
        sj_stats_df[, 2:6] <- round(sj_stats_df[, 2:6], 3)
      } else {
        # If we have fewer columns, round all numeric columns except the first (Category)
        numeric_cols <- sapply(sj_stats_df[, -1], is.numeric)
        sj_stats_df[, -1][numeric_cols] <- round(sj_stats_df[, -1][numeric_cols], 3)
      }
      table_sj_stats <- tableGrob(format_table_numbers(sj_stats_df), rows = NULL, theme = big_table_theme)
      title_sj_stats <- textGrob("Splice Junction Classification (per cell, %)", gp = gpar(fontface = "italic", fontsize = 22), vjust = -4.4)
      gt_sj_stats <- gTree(children = gList(table_sj_stats, title_sj_stats))
    }

    grid.arrange(
      num_cells_grob,
      gt_summary1,
      gt_gene_class_stats,
      gt_sj_stats,
      ncol = 1,
      heights = c(0.3, 1, 0.7, 0.9)
    )

    # Cell Summary Statistics Page 2: Read Classification
    title_read_class <- textGrob(paste(entity_label, "Classification"), gp = gpar(fontface = "italic", fontsize = 28), vjust = 0, hjust = 0.5)
    desc_counts <- textGrob(paste("Summary of per cell", if (mode == "isoforms") "counts" else "read counts", "by structural category"), gp = gpar(fontface = "italic", fontsize = 18), vjust = 0.5)
    desc_props <- textGrob(paste("Summary of per cell", count_label_lower, "percentages by structural category"), gp = gpar(fontface = "italic", fontsize = 18), vjust = 0.5)
    struct_cat_cols <- c(
      "FSM", "ISM", "NIC", "NNC", "Genic_Genomic", "Antisense", "Fusion", "Intergenic", "Genic_intron"
    )
    struct_cat_names <- c(
      "FSM", "ISM", "NIC", "NNC",
      "Genic Genomic", "Antisense", "Fusion", "Intergenic", "Genic Intron"
    )

    # Smaller table theme for these two tables
    small_table_theme <- ttheme_default(
      core = list(fg_params = list(cex = 1.2)),
      colhead = list(fg_params = list(cex = 1.2, fontface = "bold"))
    )

    # 1. Counts summary table
    count_stats <- sapply(struct_cat_cols, function(col) {
      vals <- SQANTI_cell_summary[[col]]
      c(
        Mean = mean(vals, na.rm = TRUE),
        Median = median(vals, na.rm = TRUE),
        Min = min(vals, na.rm = TRUE),
        Max = max(vals, na.rm = TRUE),
        IQR = IQR(vals, na.rm = TRUE),
        SD = sd(vals, na.rm = TRUE)
      )
    })
    count_stats_df <- data.frame(
      Category = struct_cat_names,
      t(count_stats)
    )
    colnames(count_stats_df)[2:7] <- c("Mean", "Median", "Min", "Max", "IQR", "SD")
    count_stats_df[, 2:7] <- round(count_stats_df[, 2:7], 3)
    table_count_stats <- tableGrob(format_table_numbers(count_stats_df), rows = NULL, theme = small_table_theme)

    # 2. Proportions summary table
    prop_cat_cols <- paste0(struct_cat_cols, "_prop")
    prop_stats <- sapply(prop_cat_cols, function(col) {
      vals <- SQANTI_cell_summary[[col]]
      c(
        Mean = mean(vals, na.rm = TRUE),
        Median = median(vals, na.rm = TRUE),
        Min = min(vals, na.rm = TRUE),
        Max = max(vals, na.rm = TRUE),
        IQR = IQR(vals, na.rm = TRUE),
        SD = sd(vals, na.rm = TRUE)
      )
    })
    prop_stats_df <- data.frame(
      Category = struct_cat_names,
      t(prop_stats)
    )
    colnames(prop_stats_df)[2:7] <- c("Mean", "Median", "Min", "Max", "IQR", "SD")
    prop_stats_df[, 2:7] <- round(prop_stats_df[, 2:7], 3)
    table_prop_stats <- tableGrob(format_table_numbers(prop_stats_df), rows = NULL, theme = small_table_theme)

    grid.arrange(
      title_read_class,
      desc_counts,
      table_count_stats,
      desc_props,
      table_prop_stats,
      ncol = 1,
      heights = c(0.3, 0.12, 1, 0.12, 1)
    )

    # Helper for section title pages
    section_page <- function(title) {
      grid.newpage()
      grid.draw(textGrob(title, gp = gpar(fontface = "italic", fontsize = 30, col = "black")))
    }

    # Per-cell Library Size section
    section_page("Per-cell Library Size")
    render_pdf_plot_centered("gg_reads_in_cells", width_frac = 0.5)
    if (exists("gg_isoforms_in_cells")) render_pdf_plot_centered("gg_isoforms_in_cells", width_frac = 0.5)
    render_pdf_plot_centered("gg_umis_in_cells", width_frac = 0.5)
    if (exists("gg_JCs_in_cell")) render_pdf_plot_centered("gg_JCs_in_cell", width_frac = 0.5)

    # Gene Characterization section
    section_page("Gene Characterization")
    # Genes Across Cells
    render_pdf_plot_centered("gg_genes_in_cells", width_frac = 0.5)
    render_pdf_plot("gg_annotation_of_genes_in_cell")
    render_pdf_plot("gg_annotation_of_genes_percent_in_cell")
    # Reads per Gene
    render_pdf_plot("gg_annotation_of_reads_in_cell")
    render_pdf_plot("gg_read_bins_all")
    if (mode == "isoforms" && exists("gg_isoform_bins")) {
      render_pdf_plot("gg_isoform_bins")
    }
    # UJCs per Gene
    if (mode != "isoforms" && exists("gg_ujc_bins_all")) {
      render_pdf_plot("gg_ujc_bins_all")
    }
    # Mitochondrial genes
    render_pdf_plot_centered("gg_MT_perc", width_frac = 0.5)

    # Read Length Characterization section
    section_page(paste(entity_label, "Length Characterization"))
    # Bulk Length Distribution
    render_pdf_plot("gg_bulk_all_reads")
    render_pdf_plot("gg_bulk_length_by_category")
    render_pdf_plot("gg_bulk_length_by_exon_type")
    # Overall cell-level distributions: All then Mono on next page
    render_pdf_plot("gg_read_distr")
    render_pdf_plot("gg_read_distr_mono")
    # Category-specific: print All then Mono right after
    for (tag in c("FSM", "ISM", "NIC", "NNC", "genic", "antisense", "fusion", "intergenic", "genic_intron")) {
      all_nm <- paste0("gg_", tag, "_read_distr")
      mono_nm <- paste0("gg_", tag, "_mono_read_distr")
      if (exists(all_nm)) render_pdf_plot(all_nm)
      if (exists(mono_nm)) render_pdf_plot(mono_nm)
    }
    # Reference Transcript Coverage
    render_pdf_plot("gg_ref_coverage_across_category")
    render_pdf_plot("gg_meta_transcript_coverage")
    if (exists("gg_isoforms_ref_vs_sample_lengths") && !is.null(gg_isoforms_ref_vs_sample_lengths)) {
      render_pdf_plot("gg_isoforms_ref_vs_sample_lengths")
    }

    # Structural Read Characterization section
    section_page(paste("Structural", entity_label, "Characterization"))
    # Distribution by Structural Categories
    render_pdf_plot("gg_SQANTI_across_category")
    render_pdf_plot("gg_exon_mono_by_category")
    for (nm in c(
      "gg_SQANTI_across_FSM", "gg_SQANTI_across_ISM", "gg_SQANTI_across_NIC", "gg_SQANTI_across_NNC",
      "gg_SQANTI_across_Genic", "gg_SQANTI_across_Antisense", "gg_SQANTI_across_Fusion", "gg_SQANTI_across_Intergenic",
      "gg_SQANTI_across_Genic_Intron"
    )) {
      render_pdf_plot(nm)
    }
    # Exon Counts
    render_pdf_plot("gg_exon_mean_by_category")
    if (exists("gg_exon_profile_by_category")) {
      prof_order <- c("FSM", "ISM", "NIC", "NNC", "Genic Genomic", "Antisense", "Fusion", "Intergenic", "Genic Intron")
      for (nm in prof_order) {
        if (!is.null(gg_exon_profile_by_category[[nm]])) {
          print(apply_pdf_theme(gg_exon_profile_by_category[[nm]]))
        }
      }
    }

    # Coding and Non-Coding Distributions
    if (include_ORF) {
      if (exists("gg_coding_across_category")) render_pdf_plot("gg_coding_across_category")
      if (exists("gg_non_coding_across_category")) render_pdf_plot("gg_non_coding_across_category")
    }

    # Splice Junction Characterization section
    # Compute per-structural-category SJ distributions for PDF pages

    # Find the common isoform ID column between Junctions and Classification_file
    junc_iso_key <- NULL
    for (k in c("isoform", "readID", "read_id", "ID", "read_name", "read")) {
      if (k %in% colnames(Junctions) && k %in% colnames(Classification_file)) {
        junc_iso_key <- k
        break
      }
    }

    all_cats <- structural_category_levels

    # Per-cell, per-category junction-type percentages now come straight from the cell
    # summary (see build_junc_cat_long); no per-report re-explosion of the junctions +
    # classification tables.
    junc_summ <- build_junc_cat_long(SQANTI_cell_summary)

    # Prepare plotting helpers
    fill_map_cat <- cat_fill_map
    x_labels_full <- cat_labels_pretty
    make_df_long <- function(col_name) {
      data.frame(Variable = factor(junc_summ$cat_key, levels = all_cats), Value = junc_summ[[col_name]])
    }

    p_known_can <- build_violin_plot(
      df_long = make_df_long("KnownCanonicalPerc"),
      title = "Known Canonical Splice Junctions Distribution by Structural Category Across Cells",
      x_labels = x_labels_full,
      fill_map = fill_map_cat,
      y_label = "Junctions, %",
      legend = FALSE,
      override_outline_vars = c("Genic"),
      violin_alpha = 0.7,
      box_alpha = 0.3,
      box_width = 0.05,
      x_tickangle = 45,
      violin_outline_fill = TRUE,
      box_outline_default = "grey20",
      ylim = c(0, 100)
    )
    p_known_noncan <- build_violin_plot(
      df_long = make_df_long("KnownNonCanonicalPerc"),
      title = "Known Non-canonical Splice Junctions Distribution by Structural Category Across Cells",
      x_labels = x_labels_full,
      fill_map = fill_map_cat,
      y_label = "Junctions, %",
      legend = FALSE,
      override_outline_vars = c("Genic"),
      violin_alpha = 0.7,
      box_alpha = 0.3,
      box_width = 0.05,
      x_tickangle = 45,
      violin_outline_fill = TRUE,
      box_outline_default = "grey20",
      ylim = c(0, 100)
    )
    p_novel_can <- build_violin_plot(
      df_long = make_df_long("NovelCanonicalPerc"),
      title = "Novel Canonical Splice Junctions Distribution by Structural Category Across Cells",
      x_labels = x_labels_full,
      fill_map = fill_map_cat,
      y_label = "Junctions, %",
      legend = FALSE,
      override_outline_vars = c("Genic"),
      violin_alpha = 0.7,
      box_alpha = 0.3,
      box_width = 0.05,
      x_tickangle = 45,
      violin_outline_fill = TRUE,
      box_outline_default = "grey20",
      ylim = c(0, 100)
    )
    p_novel_noncan <- build_violin_plot(
      df_long = make_df_long("NovelNonCanonicalPerc"),
      title = "Novel Non-canonical Splice Junctions Distribution by Structural Category Across Cells",
      x_labels = x_labels_full,
      fill_map = fill_map_cat,
      y_label = "Junctions, %",
      legend = FALSE,
      override_outline_vars = c("Genic"),
      violin_alpha = 0.7,
      box_alpha = 0.3,
      box_width = 0.05,
      x_tickangle = 45,
      violin_outline_fill = TRUE,
      box_outline_default = "grey20",
      ylim = c(0, 100)
    )

    section_page("Splice Junction Characterization")
    render_pdf_plot("gg_known_novel_canon")
    print(apply_pdf_theme(p_known_can))
    print(apply_pdf_theme(p_known_noncan))
    print(apply_pdf_theme(p_novel_can))
    print(apply_pdf_theme(p_novel_noncan))
    render_pdf_plot("gg_allcanon_by_category")
    if (exists("gg_rts_all_by_sjtype")) render_pdf_plot("gg_rts_all_by_sjtype")
    if (exists("gg_rts_unique_by_sjtype")) render_pdf_plot("gg_rts_unique_by_sjtype")

    # Features of Bad Quality section
    section_page("Features of Bad Quality")
    render_pdf_plot("gg_bad_feature")
    render_pdf_plot("gg_intrapriming_by_category")
    render_pdf_plot("gg_RTS_by_category")

    render_pdf_plot("gg_noncanon_by_category")
    if (exists("gg_nmd_by_category")) render_pdf_plot("gg_nmd_by_category")

    # Features of Good Quality section
    section_page("Features of Good Quality")
    render_pdf_plot("gg_good_feature")
    render_pdf_plot("gg_tss_annotation_support")
    if (CAGE_peak) render_pdf_plot("gg_cage_peak_support")
    if (polyA_motif_list) render_pdf_plot("gg_polyA_motif_support")
    render_pdf_plot("gg_canon_by_category")
    if (exists("gg_sr_support_by_category")) render_pdf_plot("gg_sr_support_by_category")
    if (exists("gg_tss_validation_by_category")) render_pdf_plot("gg_tss_validation_by_category")

    # Clustering Analysis
    if (exists("gg_umap") && !is.null(gg_umap)) {
      section_page("Clustering analysis")
      print(apply_pdf_theme(gg_umap))

      # Print UMAP by structural category if available (one per page)
      if (exists("gg_umap_by_category") && !is.null(gg_umap_by_category)) {
        for (cat_label in names(gg_umap_by_category)) {
          print(apply_pdf_theme(gg_umap_by_category[[cat_label]]))
        }
        
        # Then print out ALL the corresponding Structural Categories Violin Plots
        if (exists("gg_cat_cluster_plots") && !is.null(gg_cat_cluster_plots)) {
           for (cat_label in names(gg_cat_cluster_plots)) {
              print(apply_pdf_theme(gg_cat_cluster_plots[[cat_label]]))
           }
        }

        # Length Distribution by Cluster (PDF)
        if (exists("gg_len_cluster_plots") && !is.null(gg_len_cluster_plots)) {
          for (len_lbl in names(gg_len_cluster_plots)) {
            if (!is.null(gg_len_cluster_plots[[len_lbl]])) {
              print(apply_pdf_theme(gg_len_cluster_plots[[len_lbl]]))
            }
          }
        }
      }

      # Print Short Read Support by Cluster (Violin + UMAPs)
      if (exists("gg_sr_cluster_plots") && !is.null(gg_sr_cluster_plots)) {
        # UMAPs first (Global then Category-specific if available)
        if (exists("gg_sr_umap_plots") && !is.null(gg_sr_umap_plots)) {
          if (!is.null(gg_sr_umap_plots[[all_counts_label]])) print(apply_pdf_theme(gg_sr_umap_plots[[all_counts_label]]))
          for (label in setdiff(names(gg_sr_umap_plots), all_counts_label)) {
            print(apply_pdf_theme(gg_sr_umap_plots[[label]]))
          }
        }

        # Violin plots
        for (label in names(gg_sr_cluster_plots)) {
          print(apply_pdf_theme(gg_sr_cluster_plots[[label]]))
        }
      }

      # Print TSS Validation Support by Cluster (Violin + UMAPs)
      if (exists("gg_tss_cluster_plots") && !is.null(gg_tss_cluster_plots)) {
        # UMAPs first
        if (exists("gg_tss_umap_plots") && !is.null(gg_tss_umap_plots)) {
          if (!is.null(gg_tss_umap_plots[[all_counts_label]])) print(apply_pdf_theme(gg_tss_umap_plots[[all_counts_label]]))
          for (label in setdiff(names(gg_tss_umap_plots), all_counts_label)) {
            print(apply_pdf_theme(gg_tss_umap_plots[[label]]))
          }
        }

        # Violin plots
        for (label in names(gg_tss_cluster_plots)) {
          print(apply_pdf_theme(gg_tss_cluster_plots[[label]]))
        }
      }
    }

    # The filter sections are present only for a filtered run; their objects are built at
    # the top level before this function is called, so they are visible here.
    # The font size follows the table, so a four-row table fills the page and a long one
    # still fits on it. Padding scales with the font, so size is proportional to it.
    filter_table_page <- function(df, title) {
      df <- format_table_numbers(df)
      colnames(df) <- stringr::str_wrap(colnames(df), width = 12)
      theme_at <- function(size) ttheme_default(
        base_size = size, padding = unit(c(4, 4) * size / 12, "mm"),
        colhead = list(fg_params = list(fontface = "bold")))
      probe <- tableGrob(df, rows = NULL, theme = theme_at(12))
      page <- dev.size("in")
      fit <- min(0.85 * page[1] / convertWidth(sum(probe$widths), "in", valueOnly = TRUE),
                 0.75 * page[2] / convertHeight(sum(probe$heights), "in", valueOnly = TRUE))
      size <- max(9, min(24, 12 * fit))
      grid.arrange(textGrob(title, gp = gpar(fontface = "italic", fontsize = 24)),
                   tableGrob(df, rows = NULL, theme = theme_at(size)),
                   ncol = 1, heights = c(0.15, 1))
    }

    if (!is.null(cell_filter_counts)) {
      section_page("Cell Filtering")
      filter_table_page(cell_filter_counts, "Cell filter: input and filtered")
      if (!is.null(cell_filter_rule_counts)) filter_table_page(cell_filter_rule_counts, "Rules applied")
      if (!is.null(gg_cell_filter_reasons)) print(apply_pdf_theme(gg_cell_filter_reasons))
      if (!is.null(cell_filter_sketch)) filter_table_page(cell_filter_sketch, "Kept vs discarded")
      for (p in c(gg_cell_filter_criteria, list(gg_cell_filter_categories,
                                                 gg_cell_filter_goodq, gg_cell_filter_badq))) {
        if (!is.null(p)) print(apply_pdf_theme(p))
      }
    }

    if (!is.null(tf_counts)) {
      section_page("Isoform Filtering")
      filter_table_page(tf_counts, "Isoform filter: input and filtered")
      render_pdf_plot_centered("gg_tf_removed_per_cell", width_frac = 0.5)
      if (!is.null(gg_tf_depth)) render_pdf_plot_centered("gg_tf_depth", width_frac = 0.6)
      for (p in list(gg_tf_lost_depth, gg_tf_removed_by_cluster, gg_tf_umap_removed)) {
        if (!is.null(p)) print(apply_pdf_theme(p))
      }
      if (!is.null(tf_rule_counts)) filter_table_page(tf_rule_counts, tf_reasons_title)
      if (tf_rules_single) {
        render_pdf_plot_centered("gg_tf_removed_by_rule", width_frac = 0.5)
      } else if (!is.null(gg_tf_removed_by_rule)) {
        print(apply_pdf_theme(gg_tf_removed_by_rule))
      }
      for (p in list(gg_tf_ml_category_pct, gg_tf_ml_category_count)) {
        if (!is.null(p)) print(apply_pdf_theme(p))
      }
      if (!is.null(tf_ml_performance)) filter_table_page(tf_ml_performance, "Random forest, test set")
      if (!is.null(gg_tf_ml_importance)) print(apply_pdf_theme(gg_tf_ml_importance))
      filter_table_page(tf_category_counts, "Removed by structural category")
      for (p in list(gg_tf_categories, gg_tf_goodq, gg_tf_badq, gg_tf_cells_per_model)) {
        if (!is.null(p)) print(apply_pdf_theme(p))
      }
    }

    if (!is.null(rs_counts)) {
      section_page("Rescue and Requantification")
      filter_table_page(rs_counts, "Rescue: input and after rescue")
      filter_table_page(rs_outcome_counts, "Rescue outcomes")
      for (p in list(gg_rs_category_pct, gg_rs_category_count)) {
        if (!is.null(p)) print(apply_pdf_theme(p))
      }
      if (!is.null(rs_mapping_counts)) filter_table_page(rs_mapping_counts, "Mapping targets")
      if (!is.null(gg_rs_rescued_per_cell)) {
        render_pdf_plot_centered("gg_rs_rescued_per_cell", width_frac = 0.5)
      }
      if (!is.null(gg_rs_depth)) render_pdf_plot_centered("gg_rs_depth", width_frac = 0.6)
      for (p in list(gg_rs_outcome_per_cell, gg_rs_regained, gg_rs_by_cluster, gg_rs_umap,
                     gg_rs_categories, gg_rs_goodq, gg_rs_badq)) {
        if (!is.null(p)) print(apply_pdf_theme(p))
      }
    }

    dev.off()
  }
}

# Only the columns the report uses: on a reads-mode sample the rest are most of the memory,
# so a column the report starts using must be added here. Outside isoforms mode only the
# isoform filter section uses isoform.
REPORT_CLASS_COLS <- c("isoform", "length", "exons", "structural_category", "associated_gene",
                       "ref_length", "diff_to_TSS", "diff_to_TTS", "all_canonical", "FL",
                       "jxn_string", "CB", "filter_result", "ML_classifier", "intra_priming",
                       "cells_detected")
REPORT_JUNC_COLS <- c("isoform", "junction_category", "canonical")
file_columns <- function(path) colnames(data.table::fread(path, sep = "\t", nrows = 0))
read_report_columns <- function(path, wanted) {
  data.table::fread(path, header = TRUE, sep = "\t", select = intersect(wanted, file_columns(path)),
                    stringsAsFactors = FALSE, data.table = FALSE)
}
if (mode != "isoforms") {
  REPORT_JUNC_COLS <- setdiff(REPORT_JUNC_COLS, "isoform")
  if (!("filter_result" %in% file_columns(class.file))) {
    REPORT_CLASS_COLS <- setdiff(REPORT_CLASS_COLS, "isoform")
  }
}

Classification <- read_report_columns(class.file, REPORT_CLASS_COLS)
if (mode == "isoforms" && "FL" %in% colnames(Classification)) {
  Classification$count <- sapply(strsplit(as.character(Classification$FL), ","), function(x) sum(as.numeric(x), na.rm = TRUE))
  Classification$count[is.na(Classification$count) | Classification$count == 0] <- 1
} else {
  Classification$count <- 1
}

# Everything the isoform filter section needs from the removed models, taken before
# they are dropped. In isoforms mode a model is spread over its cells by its FL list.
summarise_removed_models <- function(cls) {
  removed <- cls$filter_result == "Artifact"
  cat_before <- tapply(cls$count, cls$structural_category, sum)
  cat_removed <- tapply(cls$count[removed], cls$structural_category[removed], sum)
  models_before <- table(cls$structural_category)
  models_removed <- table(cls$structural_category[removed])
  cats <- names(models_before)
  by_category <- data.frame(
    category = cats,
    models_before = as.numeric(models_before[cats]),
    models_removed = as.numeric(ifelse(is.na(models_removed[cats]), 0, models_removed[cats])),
    count_before = as.numeric(cat_before[cats]),
    count_removed = as.numeric(ifelse(is.na(cat_removed[cats]), 0, cat_removed[cats])),
    stringsAsFactors = FALSE
  )

  art <- cls[removed, , drop = FALSE]
  if (mode == "isoforms") {
    cbs <- strsplit(as.character(art$CB), ",", fixed = TRUE)
    fls <- strsplit(as.character(art$FL), ",", fixed = TRUE)
    pairs <- data.frame(isoform = rep(art$isoform, lengths(cbs)), CB = unlist(cbs),
                        count = as.numeric(unlist(fls)), stringsAsFactors = FALSE)
  } else {
    pairs <- data.frame(isoform = art$isoform, CB = as.character(art$CB), count = 1,
                        stringsAsFactors = FALSE)
  }

  # SQANTI3's ML filter removes a model as a classifier negative, as intra-primed, or
  # both; its filter report names the three the same way.
  ml_reasons <- NULL
  if ("ML_classifier" %in% colnames(cls)) {
    ml_negative <- art$ML_classifier %in% "Negative"
    intra_primed <- art$intra_priming %in% "TRUE"
    ml_reasons <- data.frame(
      isoform = art$isoform,
      rule = ifelse(ml_negative & intra_primed, "Both",
                    ifelse(ml_negative, "Machine learning", "Intra-priming")),
      category = art$structural_category,
      stringsAsFactors = FALSE)
  }

  cells_per_model <- NULL
  if ("cells_detected" %in% colnames(cls)) {
    cells_per_model <- data.frame(
      Verdict = factor(ifelse(removed, "Removed", "Kept"), levels = c("Kept", "Removed")),
      Value = suppressWarnings(as.numeric(cls$cells_detected))
    )
  }

  list(
    models = c(nrow(cls), sum(!removed)),
    counts = c(sum(cls$count), sum(cls$count[!removed])),
    genes = c(length(unique(cls$associated_gene)),
              length(unique(cls$associated_gene[!removed]))),
    by_category = by_category,
    pairs = pairs,
    cells_per_model = cells_per_model,
    ml_reasons = ml_reasons,
    ml_trained = "ML_classifier" %in% colnames(cls) &&
      any(cls$ML_classifier %in% c("Positive", "Negative"))
  )
}

# The isoform filter labels the classification in place, as SQANTI3 does.
tf_removed_models <- NULL
if ("filter_result" %in% colnames(Classification)) {
  if (!is.null(input_cell_summary_path)) {
    tf_removed_models <- summarise_removed_models(Classification)
  }
  Classification <- Classification[Classification$filter_result != "Artifact", , drop = FALSE]
  Classification$filter_result <- NULL
}
Junctions <- read_report_columns(junc.file, REPORT_JUNC_COLS)

# Add count column to Junctions for weighted quantification
if (mode == "isoforms") {
  # Try to join by isoform ID
  join_key <- NULL
  for (k in c("isoform", "readID", "read_id", "ID", "read_name", "read")) {
    if (k %in% colnames(Junctions) && k %in% colnames(Classification)) {
      join_key <- k
      break
    }
  }

  if (!is.null(join_key)) {
    # Assign isoform count to each junction row

    # Use match to be faster than merge/join for simple lookup
    Junctions$count <- Classification$count[match(Junctions[[join_key]], Classification[[join_key]])]
    # Handle NAs (shouldn't happen if consistent)
    Junctions$count[is.na(Junctions$count)] <- 1
  } else {
    Junctions$count <- 1
  }
} else {
  Junctions$count <- 1
}

# The cell filter labels the summary in place rather than subsetting it, so a filtered
# summary still carries every barcode plus the verdict. Drop the artifacts and the three
# bookkeeping columns so the rest of the report sees a plain cell summary.
drop_filtered_cells <- function(df) {
  if (!("filter_result" %in% colnames(df))) return(df)
  df <- df[df$filter_result == "Cell", , drop = FALSE]
  keep <- colnames(df) != "filter_result"
  df[, keep, drop = FALSE]
}

# Require precomputed cell summary produced by sqanti_sc.py
if (!is.null(cell_summary_path) && file.exists(cell_summary_path)) {
  SQANTI_cell_summary <- data.table::fread(cell_summary_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE, data.table = FALSE)
  # Everything the filter section needs is in the table BEFORE the artifacts go: the
  # discarded cells are the whole subject of that section, and nothing downstream can
  # see them.
  cell_filter_labelled <- if ("filter_result" %in% colnames(SQANTI_cell_summary)) {
    SQANTI_cell_summary
  } else {
    NULL
  }
  SQANTI_cell_summary <- drop_filtered_cells(SQANTI_cell_summary)
} else {
  stop("A precomputed cell summary is required. Pass --cell_summary <path> from sqanti_sc.py.")
}

# The SR-only pair that feeds the "SR & TSS Validation" figure. Kept under its own
# name so that figure is unaffected.
all_good_features_map <- list(
  "srjunctions_support_prop" = list(label = "SJs Validated by SRs", color = "#cd4f39"),
  "TSS_ratio_validated_prop" = list(label = "TSS Validated by SRs", color = "#FFC125")
  # Add other good features here if needed (e.g. polyA_motif_found_prop if available)
)

# The full good-quality family, matching the report's "Good quality features combined
# figure". TSSAnnotationSupport_prop needs no optional input at all -- it derives from
# diff_to_gene_TSS -- so this set is never empty, unlike the SR-only pair above.
all_goodq_features_map <- list(
  "TSSAnnotationSupport_prop" = list(label = "TSS Annotated", color = "#66C2A4"),
  "CAGE_peak_support_prop" = list(label = "Has Coverage CAGE", color = "#EE6A50"),
  "PolyA_motif_support_prop" = list(label = "Has PolyA Motif", color = "#78C679"),
  "Canonical_prop_in_cell" = list(label = "Canonical Junctions", color = "#CC6633"),
  "srjunctions_support_prop" = list(label = "SJs Support by SRs", color = "#cd4f39"),
  "TSS_ratio_validated_prop" = list(label = "TSS Support by SRs", color = "#ffc125")
)

all_bad_features_map <- list(
  "Intrapriming_prop_in_cell" = list(label = "Intrapriming", color = "#78C679"),
  "RTS_prop_in_cell" = list(label = "RT-switching", color = "#FF9933"),
  # NOT a junction proportion: the fraction of multi-exon reads/counts whose
  # all_canonical field is non_canonical, i.e. entities carrying at least one
  # non-canonical junction. Named accordingly so it is not read as a share of
  # junctions (matches SQANTI-sc_multisample_report.R's Non_canonical_prop_in_cell label).
  "Non_canonical_prop_in_cell" = list(label = paste0(count_label_plural, " with\nNon-canonical SJ"), color = "#41B6C4"),
  "NMD_prop_in_cell" = list(label = "Predicted NMD", color = "#969696")
)

# ---- Shared by the filter and rescue sections ------------------------------------
# build_violin_plot() has no dodge dimension, so paired figures are built here with its
# construction; only alpha differs, and it is what separates the two halves of a pair.
CF_VIOLIN_ALPHA <- c(Kept = 0.7, Discarded = 0.35)
CF_BOX_ALPHA <- 0.3
# Dodge slightly wider than the violin: enough that the pair never touches, not so
# much that the two stop reading as one category.
CF_DODGE <- position_dodge(width = 0.9)

cf_layers <- function(p, fills, legend_fill, alphas = CF_VIOLIN_ALPHA,
                      alpha_title = "Filter result") {
  p +
    geom_violin(position = CF_DODGE, width = 0.85, scale = "width", trim = TRUE,
                show.legend = TRUE) +
    geom_boxplot(position = CF_DODGE, width = 0.06, outlier.shape = NA,
                 alpha = CF_BOX_ALPHA, colour = "grey20", lwd = 0.3,
                 show.legend = FALSE) +
    stat_summary(fun = mean, fun.args = list(na.rm = TRUE), geom = "point",
                 shape = 4, size = 1, colour = "red", stroke = 1,
                 position = CF_DODGE, show.legend = FALSE) +
    scale_fill_manual(values = fills, guide = "none") +
    scale_colour_manual(values = fills, guide = "none") +
    scale_alpha_manual(alpha_title, values = alphas) +
    guides(alpha = guide_legend(override.aes = list(fill = legend_fill,
                                                    colour = legend_fill))) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      axis.title = element_text(size = 18),
      axis.text.y = element_text(size = 16),
      axis.text.x = element_text(size = 16, angle = 45, hjust = 1),
      legend.position = "bottom",
      legend.text = element_text(size = 14),
      legend.title = element_text(size = 16, face = "bold")
    )
}

category_features_map <- list(
  FSM_prop = list(label = "FSM", color = "#6BAED6"),
  ISM_prop = list(label = "ISM", color = "#FC8D59"),
  NIC_prop = list(label = "NIC", color = "#78C679"),
  NNC_prop = list(label = "NNC", color = "#EE6A50"),
  Genic_Genomic_prop = list(label = "Genic genomic", color = "#969696"),
  Antisense_prop = list(label = "Antisense", color = "#66C2A4"),
  Fusion_prop = list(label = "Fusion", color = "goldenrod1"),
  Intergenic_prop = list(label = "Intergenic", color = "darksalmon"),
  Genic_intron_prop = list(label = "Genic intron", color = "#41B6C4")
)

filter_category_labels <- c(
  "full-splice_match" = "FSM", "incomplete-splice_match" = "ISM",
  "novel_in_catalog" = "NIC", "novel_not_in_catalog" = "NNC",
  "genic" = "Genic genomic", "antisense" = "Antisense", "fusion" = "Fusion",
  "intergenic" = "Intergenic", "genic_intron" = "Genic intron"
)
filter_category_label <- function(x) {
  ifelse(x %in% names(filter_category_labels), filter_category_labels[x], x)
}

# One violin pair per feature of `feature_map`, split by `group`. All-NA means the
# attribute was never measured; all-zero is a real observation and stays.
filter_pair_plot <- function(df, group, feature_map, title,
                             alphas = CF_VIOLIN_ALPHA, alpha_title = "Filter result") {
  cols <- intersect(names(feature_map), colnames(df))
  cols <- cols[vapply(cols, function(cn)
    any(is.finite(suppressWarnings(as.numeric(df[[cn]])))), logical(1))]
  if (length(cols) == 0 || length(unique(group)) < 2) return(NULL)
  labs_v <- vapply(cols, function(cn) feature_map[[cn]]$label, character(1))
  fills <- vapply(cols, function(cn) feature_map[[cn]]$color, character(1))
  names(fills) <- unname(labs_v)
  d <- do.call(rbind, lapply(cols, function(cn) {
    v <- suppressWarnings(as.numeric(df[[cn]]))
    ok <- is.finite(v)
    data.frame(Feature = factor(labs_v[[cn]], levels = unname(labs_v)),
               Group = group[ok], Value = pmin(pmax(v[ok], 0), 100),
               stringsAsFactors = FALSE)
  }))
  cf_layers(
    ggplot(d, aes(x = Feature, y = Value, fill = Feature, colour = Feature,
                  alpha = Group, group = interaction(Feature, Group))),
    fills, "grey40", alphas, alpha_title
  ) + labs(title = title, x = NULL, y = paste0(count_label_plural, ", %")) +
    coord_cartesian(ylim = c(0, 100))
}

# ---- Cell filter section -------------------------------------------------------
# Built only for a filtered run, from the labelled summary captured above. The QC
# report is unchanged: cell_filter_labelled is NULL when there is no verdict column.
cell_filter_counts <- NULL
cell_filter_rule_counts <- NULL
cell_filter_sketch <- NULL
gg_cell_filter_reasons <- NULL
gg_cell_filter_goodq <- NULL
gg_cell_filter_badq <- NULL
gg_cell_filter_criteria <- NULL
gg_cell_filter_categories <- NULL

if (!is.null(cell_filter_labelled)) {
  cf_kept <- cell_filter_labelled$filter_result == "Cell"
  n_in <- nrow(cell_filter_labelled)
  n_cell <- sum(cf_kept)

  cell_filter_counts <- data.frame(
    Measure = c("Barcodes judged", "Cells kept", "Cells discarded", "Discarded (%)"),
    Value = c(n_in, n_cell, n_in - n_cell,
              round(100 * (n_in - n_cell) / max(n_in, 1), 2)),
    stringsAsFactors = FALSE
  )

  # Which metrics were criteria, and what each one cost. Read off the reasons rather
  # than the rules file: a reason is "column: value < threshold", so the column and
  # the threshold are both in it. A rule that discarded nothing leaves no reason and
  # so does not appear -- it is also the least interesting row on the page.
  cf_criteria <- character(0)
  if (!is.null(cell_filter_reasons_path) && file.exists(cell_filter_reasons_path)) {
    cf_reasons <- tryCatch(
      data.table::fread(cell_filter_reasons_path, header = TRUE, sep = "\t",
                        stringsAsFactors = FALSE, data.table = FALSE),
      error = function(e) NULL
    )
    if (!is.null(cf_reasons) && nrow(cf_reasons) > 0 &&
        "filter_reason" %in% colnames(cf_reasons)) {
      # One cell can fail several rules, so a cell is counted once per rule it failed.
      # The counts therefore sum to more than the number of discarded cells.
      parts <- unlist(strsplit(cf_reasons$filter_reason, "; ", fixed = TRUE))
      parts <- parts[nzchar(parts)]
      if (length(parts) > 0) {
        rule_text <- sub("^([^:]+): .*?([<>] .*)$", "\\1 \\2", parts)
        tab <- sort(table(rule_text), decreasing = TRUE)
        cell_filter_rule_counts <- data.frame(
          Rule = names(tab),
          `Cells failing` = as.integer(tab),
          check.names = FALSE, stringsAsFactors = FALSE
        )
        cf_criteria <- unique(sub(":.*$", "", parts))

        gg_cell_filter_reasons <- ggplot(
          cell_filter_rule_counts,
          aes(x = reorder(Rule, `Cells failing`), y = `Cells failing`)) +
          geom_col(fill = fill_color_orange, alpha = 0.85, width = 0.45) +
          coord_flip() +
          labs(title = "Cells failing each rule", x = NULL, y = "Cells") +
          theme_classic(base_size = 11) +
          theme(plot.title = element_text(size = 14, face = "bold", hjust = 0.5))
      }
    }
  }

  # What the discarded cells were actually like, beside the kept ones. Medians, so a
  # handful of extreme cells cannot carry the row.
  cf_sketch_cols <- c(count_col, "Annotated_genes", "MT_perc", "Median_length_per_cell",
                      "RTS_prop_in_cell", "Intrapriming_prop_in_cell",
                      "Non_canonical_prop_in_cell")
  cf_sketch_cols <- cf_sketch_cols[cf_sketch_cols %in% colnames(cell_filter_labelled)]
  if (length(cf_sketch_cols) > 0 && any(cf_kept) && any(!cf_kept)) {
    cell_filter_sketch <- do.call(rbind, lapply(cf_sketch_cols, function(cn) {
      v <- suppressWarnings(as.numeric(cell_filter_labelled[[cn]]))
      if (!any(is.finite(v))) return(NULL)
      data.frame(Metric = cn,
                 `Kept (median)` = round(median(v[cf_kept], na.rm = TRUE), 2),
                 `Discarded (median)` = round(median(v[!cf_kept], na.rm = TRUE), 2),
                 check.names = FALSE, stringsAsFactors = FALSE)
    }))
  }

  # Explicit labels, wording taken from the multisample report's curated registry so
  # both reports name a metric the same way. NOT derived from the column string: that
  # is what turned Non_canonical_prop_in_cell into "Non Canonical" and was removed in
  # #44. A criterion outside this map keeps its column name, which is honest rather
  # than confidently wrong.
  cf_pretty <- c(
    Counts_in_cell = "Counts per cell",
    Reads_in_cell = "Reads per cell",
    Annotated_genes = "Annotated genes per cell",
    Genes_in_cell = "Genes per cell",
    UJCs_in_cell = "UJCs per cell",
    Isoforms_in_cell = "Isoforms per cell",
    Median_length_per_cell = "Median length (bp)",
    MT_perc = "Mitochondrial (%)",
    RTS_prop_in_cell = "RT-switching (%)",
    Intrapriming_prop_in_cell = "Intrapriming (%)",
    Non_canonical_prop_in_cell = paste(count_label_plural, "with non-canonical SJ (%)"),
    NMD_prop_in_cell = "Predicted NMD (%)",
    TSSAnnotationSupport_prop = "TSS annotation support (%)",
    PolyA_motif_support_prop = "PolyA motif support (%)",
    CAGE_peak_support_prop = "CAGE peak support (%)",
    TSS_ratio_validated_prop = "TSS ratio validated (%)",
    srjunctions_support_prop = "Short-read SJ support (%)",
    FSM_prop = "FSM (%)", ISM_prop = "ISM (%)", NIC_prop = "NIC (%)",
    NNC_prop = "NNC (%)", Genic_Genomic_prop = "Genic genomic (%)",
    Antisense_prop = "Antisense (%)", Fusion_prop = "Fusion (%)",
    Intergenic_prop = "Intergenic (%)", Genic_intron_prop = "Genic intron (%)",
    Known_canonical_junctions_prop = "Known canonical SJ (%)",
    Known_non_canonical_junctions_prop = "Known non-canonical SJ (%)",
    Novel_canonical_junctions_prop = "Novel canonical SJ (%)",
    Novel_non_canonical_junctions_prop = "Novel non-canonical SJ (%)"
  )
  cf_label <- function(cn) if (cn %in% names(cf_pretty)) unname(cf_pretty[[cn]]) else cn

  # The y axis names the unit, not the metric -- the report's convention throughout is
  # "<thing>, count" / "<thing>, %" ("Genes, count", "UJCs, count", "Counts, %").
  # The metric goes in the title instead. Percentages take their own denominator: the
  # junction shares divide by junctions, everything else by the cell's reads or counts.
  cf_count_axis <- c(
    Counts_in_cell = count_axis_label,
    Reads_in_cell = count_axis_label,
    Annotated_genes = "Genes, count",
    Genes_in_cell = "Genes, count",
    UJCs_in_cell = "UJCs, count",
    Isoforms_in_cell = "Isoforms, count",
    UMIs_in_cell = "UMIs, count",
    Median_length_per_cell = "Length, bp"
  )
  cf_junction_pct <- c(
    "Known_canonical_junctions_prop", "Known_non_canonical_junctions_prop",
    "Novel_canonical_junctions_prop", "Novel_non_canonical_junctions_prop"
  )
  cf_axis <- function(cn) {
    if (cn %in% names(cf_count_axis)) return(unname(cf_count_axis[[cn]]))
    if (cn %in% cf_junction_pct) return("Junctions, %")
    if (grepl("_prop|_perc", cn)) return(paste0(count_label_plural, ", %"))
    cn
  }

  cf_verdict <- factor(ifelse(cf_kept, "Kept", "Discarded"),
                       levels = c("Kept", "Discarded"))

  # One plot PER criterion: the rules can mix counts and percentages, and a shared
  # y-axis would flatten a percentage against a depth running into the thousands.
  cf_criterion_plots <- list()
  for (cn in cf_criteria) {
    if (!(cn %in% colnames(cell_filter_labelled))) next
    v <- suppressWarnings(as.numeric(cell_filter_labelled[[cn]]))
    ok <- is.finite(v)
    if (!any(ok) || !any(cf_kept[ok]) || !any(!cf_kept[ok])) next
    d <- data.frame(Verdict = cf_verdict[ok], Value = v[ok], stringsAsFactors = FALSE)
    cf_criterion_plots[[cn]] <- cf_layers(
      ggplot(d, aes(x = Verdict, y = Value, fill = Verdict, colour = Verdict,
                    alpha = Verdict, group = Verdict)),
      # The orange the per-cell yield plots already use, so a criterion reads as the
      # same kind of quantity there and here.
      c(Kept = fill_color_orange, Discarded = fill_color_orange),
      fill_color_orange
    ) + labs(title = cf_label(cn), x = NULL, y = cf_axis(cn))
  }
  if (length(cf_criterion_plots) > 0) gg_cell_filter_criteria <- cf_criterion_plots

  # Not criteria: a systematic gap in a category means the filter removed a population
  # rather than scattered poor cells.
  gg_cell_filter_categories <- filter_pair_plot(
    cell_filter_labelled, cf_verdict, category_features_map,
    "Structural categories: kept vs discarded cells")
  # The SQANTI-specific signals: a gap here says the discarded cells differ in artifact
  # load, not merely in depth.
  gg_cell_filter_goodq <- filter_pair_plot(
    cell_filter_labelled, cf_verdict, all_goodq_features_map,
    "Good-quality attributes: kept vs discarded cells")
  gg_cell_filter_badq <- filter_pair_plot(
    cell_filter_labelled, cf_verdict, all_bad_features_map,
    "Bad-quality attributes: kept vs discarded cells")
}

# ---- Isoform filter section ----------------------------------------------------
# Built only when the isoform filter renders the report. "Input" is the summary of
# the run it filtered, "Filtered" the one recomputed from the kept models.
tf_counts <- NULL
tf_rule_counts <- NULL
tf_category_counts <- NULL
gg_tf_removed_per_cell <- NULL
gg_tf_depth <- NULL
gg_tf_lost_depth <- NULL
gg_tf_removed_by_cluster <- NULL
gg_tf_umap_removed <- NULL
gg_tf_removed_by_rule <- NULL
tf_rules_single <- FALSE
gg_tf_categories <- NULL
gg_tf_goodq <- NULL
gg_tf_badq <- NULL
gg_tf_cells_per_model <- NULL
tf_ml_performance <- NULL
gg_tf_ml_importance <- NULL
gg_tf_ml_category_pct <- NULL
gg_tf_ml_category_count <- NULL
tf_ml_importance_height <- 6
# What the filter judges and removes: collapsed models in isoforms mode, reads otherwise.
tf_unit <- if (mode == "isoforms") "isoforms" else count_label_plural_lower
tf_by_ml <- !is.null(ml_dir)
tf_reason_label <- if (tf_by_ml) "Reason" else "Rule"
tf_reasons_title <- if (tf_by_ml) "Reasons for removal" else
  paste("Rules that removed", tf_unit)

tf_theme <- theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 16)
  )

# Paired single-colour violins, as the cell filter's criteria are drawn.
tf_verdict_plot <- function(d, alphas, alpha_title, title, y_label) {
  fills <- setNames(rep(fill_color_orange, length(alphas)), names(alphas))
  cf_layers(
    ggplot(d, aes(x = Verdict, y = Value, fill = Verdict, colour = Verdict,
                  alpha = Verdict, group = Verdict)),
    fills, fill_color_orange, alphas, alpha_title
  ) + scale_y_log10(labels = scales::comma) +
    labs(title = title, x = NULL, y = y_label)
}

tf_single_violins <- function(d, title, fills, x_title = "", x_tickangle = 45, ...) {
  build_violin_plot(d, title = title, x_labels = setNames(levels(d$Variable), levels(d$Variable)),
                    fill_map = fills, x_title = x_title, x_tickangle = x_tickangle,
                    violin_outline_fill = TRUE, box_alpha = 0.3, ...)
}

depth_pair_scatter <- function(before, after, after_label) {
  d <- data.frame(before = before, after = after)
  lims <- range(c(d$before, d$after))
  ggplot(d, aes(x = before, y = after)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
    geom_point(colour = fill_color_orange, alpha = 0.6, size = 1) +
    scale_x_log10(labels = scales::comma, limits = lims) +
    scale_y_log10(labels = scales::comma, limits = lims) +
    coord_fixed() +
    labs(title = paste(count_label_plural, "per cell, input vs", after_label),
         x = paste0(count_label_plural, " per cell, input"),
         y = paste0(count_label_plural, " per cell, ", after_label)) +
    tf_theme
}

if (!is.null(tf_removed_models)) {
  tf_before <- drop_filtered_cells(data.table::fread(
    input_cell_summary_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE,
    data.table = FALSE))
  depth_before <- as.numeric(tf_before[[count_col]])
  depth_after <- as.numeric(SQANTI_cell_summary[[count_col]])[
    match(tf_before$CB, SQANTI_cell_summary$CB)]
  tf_lost <- is.na(depth_after)
  depth_after[tf_lost] <- 0
  tf_cells <- data.frame(CB = tf_before$CB, before = depth_before, after = depth_after,
                         removed_pct = 100 * (depth_before - depth_after) / depth_before,
                         stringsAsFactors = FALSE)

  tf_counts <- data.frame(
    Measure = c(if (mode == "isoforms") "Isoforms", count_label_plural,
                "Genes", "Cells"),
    Input = c(if (mode == "isoforms") tf_removed_models$models[1],
              tf_removed_models$counts[1], tf_removed_models$genes[1], nrow(tf_cells)),
    Filtered = c(if (mode == "isoforms") tf_removed_models$models[2],
                 tf_removed_models$counts[2], tf_removed_models$genes[2], sum(!tf_lost)),
    stringsAsFactors = FALSE
  )
  tf_counts$Removed <- tf_counts$Input - tf_counts$Filtered
  tf_counts$`Removed (%)` <- round(100 * tf_counts$Removed / pmax(tf_counts$Input, 1), 2)
  tf_counts[, c("Input", "Filtered", "Removed")] <- round(tf_counts[, c("Input", "Filtered", "Removed")], 2)

  # Lost cells are included here at 100%: losing everything is the extreme of the same
  # distribution, not a separate event.
  gg_tf_removed_per_cell <- tf_single_violins(
    data.frame(Variable = factor("All cells"), Value = tf_cells$removed_pct),
    paste(count_label_plural, "removed per cell"),
    c("All cells" = fill_color_orange), x_tickangle = 0)

  kept_cells <- tf_cells[!tf_lost, , drop = FALSE]
  if (nrow(kept_cells) > 0) {
    gg_tf_depth <- depth_pair_scatter(kept_cells$before, kept_cells$after, "filtered")
  }

  if (any(tf_lost) && any(!tf_lost)) {
    lost_label <- paste("No", tf_unit, "left")
    gg_tf_lost_depth <- tf_verdict_plot(
      data.frame(Verdict = factor(ifelse(tf_lost, lost_label, "Kept"),
                                  levels = c("Kept", lost_label)),
                 Value = tf_cells$before),
      setNames(c(0.7, 0.35), c("Kept", lost_label)), "Cells",
      paste(count_label_plural, "per cell in the input"),
      count_axis_label)
  }

  if (exists("umap_df")) {
    by_cluster <- merge(umap_df, tf_cells, by.x = "Barcode", by.y = "CB")
    if (nrow(by_cluster) > 0) {
      clusters <- levels(droplevels(by_cluster$Cluster))
      gg_tf_removed_by_cluster <- tf_single_violins(
        data.frame(Variable = factor(by_cluster$Cluster, levels = clusters),
                   Value = by_cluster$removed_pct),
        paste(count_label_plural, "removed per cell, by cluster"),
        setNames(scales::hue_pal()(length(clusters)), clusters),
        x_title = "Cluster", x_tickangle = 0)
      if (max(by_cluster$removed_pct) > 0) {
        gg_tf_umap_removed <- build_continuous_umap(
          by_cluster, "removed_pct", paste(count_label_plural, "removed per cell"))
      }
    }
  }

  # A model failing several alternative rule-sets lists every rule it failed, so it is
  # counted under each and the shares can sum to more than the total removed. The ML
  # filter's reasons are exclusive.
  rule_map <- NULL
  if (!is.null(isoform_filter_reasons_path)) {
    reasons <- data.table::fread(isoform_filter_reasons_path, header = TRUE, sep = "\t",
                                 stringsAsFactors = FALSE, data.table = FALSE)
    parts <- strsplit(as.character(reasons$filter_reason), "; ", fixed = TRUE)
    rule_map <- unique(data.frame(
      isoform = rep(reasons$isoform, lengths(parts)),
      rule = sub("^([^:]+): .*?([<>] .*)$", "\\1 \\2", unlist(parts)),
      stringsAsFactors = FALSE))
    rule_map <- rule_map[nzchar(rule_map$rule), , drop = FALSE]
  } else if (!is.null(tf_removed_models$ml_reasons)) {
    rule_map <- tf_removed_models$ml_reasons
  }

  if (!is.null(rule_map)) {
    if (nrow(rule_map) > 0) {
      pairs <- data.table::as.data.table(tf_removed_models$pairs)
      by_rule <- pairs[data.table::as.data.table(rule_map), on = "isoform",
                       allow.cartesian = TRUE, nomatch = 0]
      rule_totals <- by_rule[, list(removed = sum(count, na.rm = TRUE)), by = "rule"]
      rule_totals <- rule_totals[order(-rule_totals$removed)]
      rules <- rule_totals$rule
      models_per_rule <- table(rule_map$rule)[rules]

      tf_rule_counts <- setNames(data.frame(rules, stringsAsFactors = FALSE), tf_reason_label)
      if (mode == "isoforms") {
        tf_rule_counts$`Isoforms removed` <- as.integer(models_per_rule)
        tf_rule_counts$`Isoforms removed (%)` <-
          round(100 * as.integer(models_per_rule) / tf_removed_models$models[1], 2)
      }
      tf_rule_counts[[paste(count_label_plural, "removed")]] <- round(rule_totals$removed, 2)
      tf_rule_counts[[paste0(count_label_plural, " removed (%)")]] <-
        round(100 * rule_totals$removed / tf_removed_models$counts[1], 2)

      per_cell <- by_rule[, list(removed = sum(count, na.rm = TRUE)), by = c("CB", "rule")]
      d <- do.call(rbind, lapply(rules, function(r) {
        sub_r <- per_cell[per_cell$rule == r]
        v <- sub_r$removed[match(tf_cells$CB, sub_r$CB)]
        v[is.na(v)] <- 0
        data.frame(Variable = r, Value = 100 * v / tf_cells$before, stringsAsFactors = FALSE)
      }))
      d$Variable <- factor(d$Variable, levels = rules)
      # One violin is drawn as the report's other single violins: narrow, label level.
      tf_rules_single <- length(rules) == 1
      gg_tf_removed_by_rule <- tf_single_violins(
        d, paste(count_label_plural, "removed per cell, by", tolower(tf_reason_label)),
        setNames(rep(fill_color_orange, length(rules)), rules),
        x_tickangle = if (tf_rules_single) 0 else 45)
    }
  }

  # Only when this run trained: SQANTI3 writes these files under fixed names and leaves
  # an earlier run's in place when it skips training.
  if (tf_by_ml && tf_removed_models$ml_trained) {
    imp_file <- file.path(ml_dir, "classifier_variable-importance_table.txt")
    if (file.exists(imp_file)) {
      imp <- read.delim(imp_file, header = FALSE, col.names = c("variable", "importance"),
                        stringsAsFactors = FALSE)
      imp$variable <- factor(imp$variable, levels = imp$variable[order(imp$importance)])
      tf_ml_importance_height <- max(5, 1.5 + 0.3 * nrow(imp))
      gg_tf_ml_importance <- ggplot(imp, aes(x = variable, y = importance)) +
        geom_col(fill = fill_color_orange, colour = fill_color_orange, alpha = 0.7,
                 width = 0.7) +
        coord_flip() +
        labs(title = "Variable importance in the random forest", x = NULL,
             y = "Importance, mean decrease in Gini") +
        tf_theme
    }

    stats_file <- file.path(ml_dir, "testSet_stats.txt")
    summary_file <- file.path(ml_dir, "testSet_summary.txt")
    cm_file <- file.path(ml_dir, "testSet_confusionMatrix.txt")
    if (all(file.exists(c(stats_file, summary_file, cm_file)))) {
      stats <- read.delim(stats_file, header = FALSE, col.names = c("metric", "value"),
                          stringsAsFactors = FALSE)
      roc <- read.table(summary_file, header = FALSE, col.names = c("metric", "value"),
                        stringsAsFactors = FALSE)
      cm <- read.delim(cm_file, stringsAsFactors = FALSE)
      stat_of <- function(df, m) as.numeric(df$value[match(m, df$metric)])
      tf_ml_performance <- data.frame(
        Measure = c("AUC", "Accuracy", "Sensitivity", "Specificity",
                    paste(tools::toTitleCase(tf_unit), "in the test set")),
        Value = c(round(c(stat_of(roc, "ROC"), stat_of(stats, "Accuracy"),
                          stat_of(stats, "Sensitivity"), stat_of(stats, "Specificity")), 3),
                  sum(cm$Freq)),
        stringsAsFactors = FALSE)
    }
  }

  bc <- tf_removed_models$by_category
  bc <- bc[order(match(bc$category, names(filter_category_labels))), , drop = FALSE]
  tf_category_counts <- data.frame(
    Category = filter_category_label(bc$category),
    stringsAsFactors = FALSE
  )
  if (mode == "isoforms") {
    tf_category_counts$`Isoforms, input` <- bc$models_before
    tf_category_counts$`Isoforms, filtered` <- bc$models_before - bc$models_removed
    tf_category_counts$`Isoforms removed` <- bc$models_removed
    tf_category_counts$`Isoforms removed (%)` <-
      round(100 * bc$models_removed / pmax(bc$models_before, 1), 2)
  }
  tf_category_counts[[paste0(count_label_plural, ", input")]] <- round(bc$count_before, 2)
  tf_category_counts[[paste0(count_label_plural, ", filtered")]] <-
    round(bc$count_before - bc$count_removed, 2)
  tf_category_counts[[paste(count_label_plural, "removed")]] <- round(bc$count_removed, 2)
  tf_category_counts[[paste0(count_label_plural, " removed (%)")]] <-
    round(100 * bc$count_removed / pmax(bc$count_before, 1), 2)

  # Which categories each ML reason hit, as SQANTI3's own filter report shows it. Counted
  # in the unit the filter judges, so a share is of the category's isoforms (or reads).
  ml_r <- tf_removed_models$ml_reasons
  if (!is.null(ml_r) && nrow(ml_r) > 0) {
    reason_fill <- c("Machine learning" = "#00B0A5", "Intra-priming" = "#E1744E",
                     "Both" = "#FAC24A")
    by_reason <- as.data.frame(table(category = factor(ml_r$category, levels = bc$category),
                                     Reason = factor(ml_r$rule, levels = names(reason_fill))),
                               stringsAsFactors = FALSE)
    by_reason <- by_reason[by_reason$Freq > 0, , drop = FALSE]
    by_reason$pct <- 100 * by_reason$Freq / bc$models_before[match(by_reason$category, bc$category)]
    by_reason$Category <- factor(filter_category_label(by_reason$category),
                                 levels = filter_category_label(bc$category))
    by_reason$Reason <- factor(by_reason$Reason,
                               levels = intersect(names(reason_fill), by_reason$Reason))
    unit_title <- tools::toTitleCase(tf_unit)
    reason_bars <- function(y, y_label) {
      ggplot(by_reason, aes(x = Category, y = .data[[y]], fill = Reason)) +
        geom_col(width = 0.7) +
        scale_fill_manual(values = reason_fill, breaks = levels(by_reason$Reason)) +
        labs(title = paste(unit_title, "removed by reason and structural category"),
             x = NULL, y = y_label) +
        tf_theme +
        theme(axis.text.x = element_text(angle = 45, hjust = 1),
              legend.text = element_text(size = 14),
              legend.title = element_text(size = 16, face = "bold"))
    }
    gg_tf_ml_category_pct <- reason_bars("pct", paste0(unit_title, ", %"))
    gg_tf_ml_category_count <- reason_bars("Freq", paste0(unit_title, ", count")) +
      scale_y_continuous(labels = scales::comma)
  }

  # Same cells on both sides, so a shift is the filter changing those cells rather than
  # the loss of the cells it emptied.
  surv <- kept_cells$CB
  pair_cols <- intersect(
    c(names(category_features_map), names(all_goodq_features_map), names(all_bad_features_map)),
    intersect(colnames(tf_before), colnames(SQANTI_cell_summary)))
  tf_pairs <- rbind(tf_before[match(surv, tf_before$CB), pair_cols, drop = FALSE],
                    SQANTI_cell_summary[match(surv, SQANTI_cell_summary$CB), pair_cols, drop = FALSE])
  tf_stage <- factor(rep(c("Input", "Filtered"), each = length(surv)),
                     levels = c("Input", "Filtered"))
  tf_stage_alpha <- c(Input = 0.7, Filtered = 0.35)
  gg_tf_categories <- filter_pair_plot(
    tf_pairs, tf_stage, category_features_map,
    "Structural categories per cell, input vs filtered", tf_stage_alpha, "Filtering")
  gg_tf_goodq <- filter_pair_plot(
    tf_pairs, tf_stage, all_goodq_features_map,
    "Good-quality attributes per cell, input vs filtered", tf_stage_alpha, "Filtering")
  gg_tf_badq <- filter_pair_plot(
    tf_pairs, tf_stage, all_bad_features_map,
    "Bad-quality attributes per cell, input vs filtered", tf_stage_alpha, "Filtering")

  cpm <- tf_removed_models$cells_per_model
  if (!is.null(cpm)) {
    cpm <- cpm[!is.na(cpm$Value) & cpm$Value > 0, , drop = FALSE]
    if (length(unique(cpm$Verdict)) == 2) {
      gg_tf_cells_per_model <- tf_verdict_plot(
        cpm, c(Kept = 0.7, Removed = 0.35), "Isoforms",
        "Cells each isoform is found in", "Cells, count")
    }
  }
}

# ---- Rescue section --------------------------------------------------------------
# Built only when rescue renders the report. "Input" is the isoform filter's output,
# whose labelled classification still holds the removed models and their cells.
rs_counts <- NULL
rs_outcome_counts <- NULL
rs_mapping_counts <- NULL
gg_rs_category_pct <- NULL
gg_rs_category_count <- NULL
gg_rs_rescued_per_cell <- NULL
gg_rs_outcome_per_cell <- NULL
gg_rs_depth <- NULL
gg_rs_regained <- NULL
gg_rs_by_cluster <- NULL
gg_rs_umap <- NULL
gg_rs_categories <- NULL
gg_rs_goodq <- NULL
gg_rs_badq <- NULL

RS_OUTCOMES <- c("Automatic rescue", "Mapping to kept isoforms",
                 "Mapping to reference transcripts", "No target found", "Not eligible")
rs_outcome_fill <- setNames(c("#2a78d6", "#eb6834", "#1baf7a", "#9a9a9a", "#cfcfcf"),
                            RS_OUTCOMES)

# A model's cells and counts as rescue reads them (transcript_rescue._cell_counts):
# placeholder barcodes hold no cell, and a count that is not a number counts as one.
rs_cell_pairs <- function(cls) {
  cbs <- strsplit(as.character(cls$CB), ",", fixed = TRUE)
  fls <- strsplit(as.character(cls$FL), ",", fixed = TRUE)
  off <- lengths(fls) != lengths(cbs)
  fls[off] <- lapply(cbs[off], function(x) rep(NA_character_, length(x)))
  count <- suppressWarnings(as.numeric(unlist(fls)))
  count[is.na(count)] <- 1
  d <- data.table::data.table(isoform = rep(as.character(cls$isoform), lengths(cbs)),
                              CB = as.character(unlist(cbs)), count = count)
  d[!is.na(d$CB) & !(d$CB %in% c("", "NA", "unassigned", "-", "*"))]
}

if (mode == "isoforms" && !is.null(rescue_input_path) && !is.null(rescue_table_path) &&
    !is.null(rescue_mode) && !is.null(input_cell_summary_path)) {
  rs_in <- data.table::fread(
    rescue_input_path, header = TRUE, sep = "\t", colClasses = "character",
    select = c("isoform", "structural_category", "associated_gene", "CB", "FL",
               "filter_result"),
    data.table = FALSE)
  rs_table <- data.table::fread(rescue_table_path, header = TRUE, sep = "\t",
                                colClasses = "character", data.table = FALSE)
  rs_before <- drop_filtered_cells(data.table::fread(
    input_cell_summary_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE,
    data.table = FALSE))

  rs_removed <- rs_in$filter_result == "Artifact"
  art <- rs_in[rs_removed, , drop = FALSE]
  # SQANTI3 keeps a removed model's mapping targets of one origin only (kept models
  # first), so the first row of each says how all its counts were rescued.
  first <- !duplicated(rs_table$artifact)
  outcome_of <- setNames(
    ifelse(rs_table$rescue_mode[first] == "automatic", RS_OUTCOMES[1],
           ifelse(rs_table$origin[first] == "lr_defined", RS_OUTCOMES[2], RS_OUTCOMES[3])),
    rs_table$artifact[first])
  art_outcome <- unname(outcome_of[art$isoform])
  # Only full rescue's mapping can fail: automatic rescue gives every model it takes its
  # reference. Any other model without a target was never tried.
  rs_full <- rescue_mode == "full"
  tried <- if (rs_full) {
    data.table::fread(rescue_candidates_path, select = "isoform", colClasses = "character")$isoform
  } else character(0)
  no_target <- is.na(art_outcome)
  art_outcome[no_target] <- ifelse(art$isoform[no_target] %in% tried, RS_OUTCOMES[4],
                                   RS_OUTCOMES[5])
  outcomes <- if (rs_full) RS_OUTCOMES else RS_OUTCOMES[c(1, 5)]

  rp <- rs_cell_pairs(art)
  at <- match(rp$isoform, art$isoform)
  rp$outcome <- art_outcome[at]
  rp$category <- art$structural_category[at]

  rs_counts <- data.frame(
    Measure = c("Isoforms", count_label_plural, "Genes", "Cells"),
    Input = c(sum(!rs_removed), sum(as.numeric(rs_before[[count_col]]), na.rm = TRUE),
              length(unique(rs_in$associated_gene[!rs_removed])), nrow(rs_before)),
    `After rescue` = c(nrow(Classification),
                       sum(as.numeric(SQANTI_cell_summary[[count_col]]), na.rm = TRUE),
                       length(unique(Classification$associated_gene)),
                       nrow(SQANTI_cell_summary)),
    check.names = FALSE, stringsAsFactors = FALSE
  )
  rs_counts$Rescued <- rs_counts$`After rescue` - rs_counts$Input
  rs_counts$`Rescued (%)` <- round(100 * rs_counts$Rescued / pmax(rs_counts$Input, 1), 2)
  rs_counts[, c("Input", "After rescue", "Rescued")] <-
    round(rs_counts[, c("Input", "After rescue", "Rescued")], 2)

  n_models <- c(nrow(art), as.integer(table(factor(art_outcome, levels = outcomes))))
  by_outcome <- tapply(rp$count, factor(rp$outcome, levels = outcomes), sum)
  n_counts <- c(sum(rp$count), ifelse(is.na(by_outcome), 0, by_outcome))
  rs_outcome_counts <- data.frame(Outcome = c("Removed by the isoform filter", outcomes),
                                  stringsAsFactors = FALSE)
  rs_outcome_counts$Isoforms <- n_models
  rs_outcome_counts$`Isoforms (%)` <- round(100 * n_models / max(n_models[1], 1), 2)
  rs_outcome_counts[[count_label_plural]] <- round(n_counts, 2)
  rs_outcome_counts[[paste0(count_label_plural, " (%)")]] <-
    round(100 * n_counts / max(n_counts[1], 1), 2)

  if (rs_full) {
    mp <- rs_table[rs_table$rescue_mode != "automatic", , drop = FALSE]
    # Tied targets share a model's counts by their own counts across the sample, evenly
    # when none has any, as rescue splits them.
    targets <- rs_in[!rs_removed & rs_in$isoform %in% mp$assigned_transcript, , drop = FALSE]
    weight <- rs_cell_pairs(targets)[, list(w = sum(count)), by = "isoform"]
    mp$w <- weight$w[match(mp$assigned_transcript, weight$isoform)]
    mp$w[is.na(mp$w)] <- 0
    w_sum <- ave(mp$w, mp$artifact, FUN = sum)
    mp$share <- ifelse(w_sum > 0, mp$w / w_sum, 1 / ave(mp$w, mp$artifact, FUN = length))
    art_total <- rp[, list(total = sum(count)), by = "isoform"]
    mp$moved <- mp$share * art_total$total[match(mp$artifact, art_total$isoform)]
    mp$moved[is.na(mp$moved)] <- 0
    target_gene <- Classification$associated_gene[match(mp$assigned_transcript,
                                                        Classification$isoform)]
    mp$other_gene <- (target_gene != art$associated_gene[match(mp$artifact, art$isoform)]) %in% TRUE

    n_mapped <- length(unique(mp$artifact))
    counts_mapped <- sum(mp$moved)
    tied <- unique(mp$artifact[duplicated(mp$artifact)])
    n_iso <- c(length(tied), length(unique(mp$artifact[mp$other_gene])))
    n_cts <- c(sum(mp$moved[mp$artifact %in% tied]), sum(mp$moved[mp$other_gene]))
    rs_mapping_counts <- data.frame(
      Measure = c("Split between tied targets", "Target in another gene"),
      stringsAsFactors = FALSE)
    rs_mapping_counts$Isoforms <- n_iso
    rs_mapping_counts$`Isoforms (% of mapped)` <- round(100 * n_iso / max(n_mapped, 1), 2)
    rs_mapping_counts[[count_label_plural]] <- round(n_cts, 2)
    rs_mapping_counts[[paste0(count_label_plural, " (% of mapped)")]] <-
      round(100 * n_cts / max(counts_mapped, 1e-12), 2)
  }

  if (nrow(rp) > 0) {
    by_cat <- rp[, list(n = sum(count)), by = c("category", "outcome")]
    cat_order <- intersect(names(filter_category_labels), by_cat$category)
    cat_order <- c(cat_order, setdiff(unique(by_cat$category), cat_order))
    cat_total <- by_cat[, list(total = sum(n)), by = "category"]
    by_cat$pct <- 100 * by_cat$n / cat_total$total[match(by_cat$category, cat_total$category)]
    by_cat$Category <- factor(filter_category_label(by_cat$category),
                              levels = filter_category_label(cat_order))
    by_cat$Outcome <- factor(by_cat$outcome, levels = outcomes)
    outcome_bars <- function(y, y_label) {
      ggplot(by_cat, aes(x = Category, y = .data[[y]], fill = Outcome)) +
        geom_col(width = 0.7, colour = "white", linewidth = 0.3) +
        scale_fill_manual(values = rs_outcome_fill, breaks = outcomes) +
        labs(title = "Rescue outcome by structural category", x = NULL, y = y_label) +
        tf_theme +
        theme(axis.text.x = element_text(angle = 45, hjust = 1),
              legend.text = element_text(size = 14),
              legend.title = element_text(size = 16, face = "bold"))
    }
    gg_rs_category_pct <- outcome_bars("pct", paste0("% of removed ", count_label_plural_lower))
    gg_rs_category_count <- outcome_bars("n", paste("Removed", count_label_plural_lower)) +
      scale_y_continuous(labels = scales::comma)
  }

  per_cell <- rp[, list(removed = sum(count),
                        unrescued = sum(count[outcome %in% RS_OUTCOMES[4:5]])), by = "CB"]
  per_cell <- per_cell[per_cell$removed > 0]
  per_cell$rescued_pct <- 100 * (per_cell$removed - per_cell$unrescued) / per_cell$removed
  share_label <- paste0("% of the cell's removed ", count_label_plural_lower)

  if (nrow(per_cell) > 0) {
    gg_rs_rescued_per_cell <- tf_single_violins(
      data.frame(Variable = factor("All cells"), Value = per_cell$rescued_pct),
      "Rescued share per cell", c("All cells" = fill_color_orange), x_tickangle = 0,
      y_label = share_label)

    by_cell_outcome <- rp[, list(n = sum(count)), by = c("CB", "outcome")]
    d <- do.call(rbind, lapply(outcomes, function(o) {
      sub_o <- by_cell_outcome[by_cell_outcome$outcome == o]
      v <- sub_o$n[match(per_cell$CB, sub_o$CB)]
      v[is.na(v)] <- 0
      data.frame(Variable = o, Value = 100 * v / per_cell$removed, stringsAsFactors = FALSE)
    }))
    d$Variable <- factor(d$Variable, levels = outcomes)
    gg_rs_outcome_per_cell <- tf_single_violins(
      d, "Rescue outcome per cell", rs_outcome_fill[outcomes], y_label = share_label)

    if (exists("umap_df")) {
      by_cluster <- merge(umap_df, as.data.frame(per_cell), by.x = "Barcode", by.y = "CB")
      if (nrow(by_cluster) > 0) {
        clusters <- levels(droplevels(by_cluster$Cluster))
        gg_rs_by_cluster <- tf_single_violins(
          data.frame(Variable = factor(by_cluster$Cluster, levels = clusters),
                     Value = by_cluster$rescued_pct),
          "Rescued share per cell, by cluster",
          setNames(scales::hue_pal()(length(clusters)), clusters),
          x_title = "Cluster", x_tickangle = 0, y_label = share_label)
        if (max(by_cluster$rescued_pct) > 0) {
          gg_rs_umap <- build_continuous_umap(
            by_cluster, "rescued_pct", "Rescued share per cell")
        }
      }
    }
  }

  depth_in <- as.numeric(rs_before[[count_col]])
  depth_after <- as.numeric(SQANTI_cell_summary[[count_col]])[
    match(rs_before$CB, SQANTI_cell_summary$CB)]
  both <- !is.na(depth_after) & depth_in > 0
  if (any(both)) {
    gg_rs_depth <- depth_pair_scatter(depth_in[both], depth_after[both], "after rescue")
  }

  regained <- !(SQANTI_cell_summary$CB %in% rs_before$CB)
  if (any(regained) && any(!regained)) {
    cell_groups <- c("Input cells", "Rescued cells")
    gg_rs_regained <- tf_verdict_plot(
      data.frame(Verdict = factor(ifelse(regained, cell_groups[2], cell_groups[1]),
                                  levels = cell_groups),
                 Value = as.numeric(SQANTI_cell_summary[[count_col]])),
      setNames(c(0.7, 0.35), cell_groups), "Cells",
      paste(count_label_plural, "per cell after rescue"),
      count_axis_label) +
      theme(legend.position = "none", axis.text.x = element_text(angle = 0, hjust = 0.5))
  }

  # Same cells on both sides, so a shift is what rescue added to them.
  surv <- intersect(rs_before$CB, SQANTI_cell_summary$CB)
  pair_cols <- intersect(
    c(names(category_features_map), names(all_goodq_features_map), names(all_bad_features_map)),
    intersect(colnames(rs_before), colnames(SQANTI_cell_summary)))
  rs_pairs <- rbind(rs_before[match(surv, rs_before$CB), pair_cols, drop = FALSE],
                    SQANTI_cell_summary[match(surv, SQANTI_cell_summary$CB), pair_cols,
                                        drop = FALSE])
  rs_stage <- factor(rep(c("Input", "After rescue"), each = length(surv)),
                     levels = c("Input", "After rescue"))
  rs_stage_alpha <- c(Input = 0.7, `After rescue` = 0.35)
  gg_rs_categories <- filter_pair_plot(
    rs_pairs, rs_stage, category_features_map,
    "Structural categories per cell, input vs after rescue", rs_stage_alpha, "Rescue")
  gg_rs_goodq <- filter_pair_plot(
    rs_pairs, rs_stage, all_goodq_features_map,
    "Good-quality attributes per cell, input vs after rescue", rs_stage_alpha, "Rescue")
  gg_rs_badq <- filter_pair_plot(
    rs_pairs, rs_stage, all_bad_features_map,
    "Bad-quality attributes per cell, input vs after rescue", rs_stage_alpha, "Rescue")
}

# Generate reports based on format
if (report.format == "pdf" || report.format == "both") {
  generate_sqantisc_plots(
    SQANTI_cell_summary,
    Classification,
    Junctions,
    report_output
  )
}

if (report.format == "html" || report.format == "both") {
  # Generate plots first so they're available for Rmd
  if (report.format == "html") {
    generate_sqantisc_plots(
      SQANTI_cell_summary,
      Classification,
      Junctions,
      report_output,
      generate_pdf = FALSE
    )
  }
  # Set up HTML report generation
  # Get the directory where this R script is located (utilities folder)
  cmd_args <- commandArgs(trailingOnly = FALSE)
  script_arg <- cmd_args[grep("--file=", cmd_args)]
  if (length(script_arg) > 0) {
    script_path <- gsub("--file=", "", script_arg)
    script_dir <- dirname(normalizePath(script_path))
  } else {
    stop("Cannot determine script location")
  }

  rmd_file <- file.path(script_dir, "SQANTI-sc_report.Rmd")
  css_file <- file.path(script_dir, "style.css")

  # Check if Rmd file exists
  if (!file.exists(rmd_file)) {
    stop(
      "R Markdown file not found: ", rmd_file,
      "\nPlease ensure SQANTI-sc_report.Rmd is in the same directory as this script."
    )
  }

  # Copy CSS file to output directory if it exists
  if (file.exists(css_file)) {
    css_output <- file.path(dirname(report_output), "style.css")
    file.copy(css_file, css_output, overwrite = TRUE)
  }

  # Generate HTML report
  html_output_file <- paste0(report_output, ".html")

  message("Generating HTML report...")

  rmarkdown::render(
    input = rmd_file,
    output_file = html_output_file,
    output_dir = dirname(report_output),
    intermediates_dir = dirname(report_output),
    quiet = FALSE,
    envir = globalenv()
  )

  # Cleanup: remove the copied CSS file
  if (exists("css_output") && file.exists(css_output)) {
    file.remove(css_output)
  }

  message("HTML report generated: ", html_output_file)
}
