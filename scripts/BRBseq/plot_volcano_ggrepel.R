# ============================================================
# K562 BRB-seq: Final volcano plots using ggplot2 + ggrepel
# All 22 selected heatmap genes labelled
# ============================================================

.libPaths(c(file.path(Sys.getenv("HOME"), "R/library"), .libPaths()))

suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(ggrepel)
})

# ------------------------------------------------------------
# 1. Settings
# ------------------------------------------------------------

output_dir <- "results/volcano"
panel_file <- "results/heatmap_8d_panel/selected_genes.tsv"

timepoints <- c("6h", "1d", "2d", "3d", "4d", "7d", "8d")

genes_of_interest <- c("ZBTB2", "PBX2")

padj_cutoff <- 0.05
lfc_cutoff <- 1

plot_colours <- c(
    "Not significant" = "grey75",
    "Upregulated" = "#D55E00",
    "Downregulated" = "#0072B2"
)

# ------------------------------------------------------------
# 2. Load heatmap gene panel
# ------------------------------------------------------------

cat("Loading heatmap gene selection...\n")

panel_table <- fread(panel_file)

heatmap_de_ids <- unique(
    panel_table[
        !gene_symbol %in% genes_of_interest,
        feature_id
    ]
)

if (length(heatmap_de_ids) != 20) {
    stop("Expected 20 DE genes. Found: ", length(heatmap_de_ids))
}

if (!all(genes_of_interest %in% panel_table$gene_symbol)) {
    stop("ZBTB2 and PBX2 missing from selected gene list.")
}

cat("Selected DE genes:", length(heatmap_de_ids), "\n")
cat("Genes of interest:", paste(genes_of_interest, collapse = ", "), "\n")

# Common x-axis range across all seven comparisons.
# Include every highlighted gene and reduce excess whitespace.

all_lfc <- numeric()
highlighted_lfc <- numeric()

for (tp_axis in timepoints) {

    comparison_axis <- paste0(tp_axis, "_vs_0h")

    f <- file.path(
        output_dir,
        paste0("DESeq2_", comparison_axis, ".tsv")
    )

    tmp <- fread(
        f,
        select = c("feature_id", "log2FoldChange")
    )

    tmp <- tmp[is.finite(log2FoldChange)]

    all_lfc <- c(all_lfc, tmp$log2FoldChange)

    highlighted_lfc <- c(
        highlighted_lfc,
        tmp[
            feature_id %in% panel_table$feature_id,
            log2FoldChange
        ]
    )
}

x_limit <- max(
    as.numeric(quantile(abs(all_lfc), 0.995, na.rm = TRUE)),
    max(abs(highlighted_lfc), na.rm = TRUE)
) * 1.08

x_limit <- ceiling(x_limit * 2) / 2

cat("Common x-axis range:", -x_limit, "to", x_limit, "\\n")


# ------------------------------------------------------------
# 3. Plot each comparison
# ------------------------------------------------------------

for (tp in timepoints) {

    comparison <- paste0(tp, "_vs_0h")

    result_file <- file.path(
        output_dir,
        paste0("DESeq2_", comparison, ".tsv")
    )

    cat("\n====================================\n")
    cat("Plotting:", comparison, "\n")
    cat("====================================\n")

    if (!file.exists(result_file)) {
        stop("Missing result file: ", result_file)
    }

    res <- fread(result_file)

    required <- c(
        "feature_id",
        "gene_symbol",
        "log2FoldChange",
        "padj"
    )

    if (!all(required %in% names(res))) {
        stop("Missing required DESeq2 columns in ", result_file)
    }

    # Remove genes without valid statistics
    df <- as.data.frame(res)

    df <- df[
        is.finite(df$log2FoldChange) &
        !is.na(df$padj),
        ,
        drop = FALSE
    ]

    if (nrow(df) == 0) {
        stop("No valid genes in ", comparison)
    }

    # Volcano plot y-axis
    df$neg_log10_padj <- -log10(
        pmax(df$padj, .Machine$double.xmin)
    )

    y_max <- max(df$neg_log10_padj)

    y_limit <- max(5, min(50, y_max * 1.1))

    df$plot_y <- pmin(df$neg_log10_padj, y_limit)

    # Classify differential expression
    df$category <- "Not significant"

    df$category[
        df$padj < padj_cutoff &
        df$log2FoldChange >= lfc_cutoff
    ] <- "Upregulated"

    df$category[
        df$padj < padj_cutoff &
        df$log2FoldChange <= -lfc_cutoff
    ] <- "Downregulated"

    df$category <- factor(
        df$category,
        levels = names(plot_colours)
    )

    # Selected 20 DE genes, matched by feature ID
    panel_df <- df[
        df$feature_id %in% heatmap_de_ids,
        ,
        drop = FALSE
    ]

    # ZBTB2 and PBX2
    goi_df <- df[
        df$gene_symbol %in% genes_of_interest,
        ,
        drop = FALSE
    ]

    cat("Heatmap genes present:", nrow(panel_df), "/20\n")
    cat("Genes of interest present:", nrow(goi_df), "/2\n")

    # --------------------------------------------------------
    # 4. Build volcano plot
    # --------------------------------------------------------

    p <- ggplot(
        df,
        aes(x = log2FoldChange, y = plot_y)
    ) +

        # All genes
        geom_point(
            aes(colour = category),
            size = 1.5,
            alpha = 0.75
        ) +

        # Significance thresholds
        geom_vline(
            xintercept = c(-lfc_cutoff, lfc_cutoff),
            linetype = "dashed",
            colour = "black",
            linewidth = 0.4
        ) +

        geom_hline(
            yintercept = -log10(padj_cutoff),
            linetype = "dashed",
            colour = "black",
            linewidth = 0.4
        ) +

        # Top 20 heatmap genes: black outlined circles
        geom_point(
            data = panel_df,
            aes(
                x = log2FoldChange,
                y = plot_y,
                shape = "Top 20 heatmap genes"
            ),
            inherit.aes = FALSE,
            colour = "black",
            fill = NA,
            size = 3.1,
            stroke = 0.9
        ) +

        # ZBTB2 and PBX2: yellow circles
        geom_point(
            data = goi_df,
            aes(
                x = log2FoldChange,
                y = plot_y,
                shape = "ZBTB2 / PBX2"
            ),
            inherit.aes = FALSE,
            colour = "black",
            fill = "#F0E442",
            size = 3.8,
            stroke = 1
        ) +

        # Label the 20 selected DE genes
        geom_text_repel(
            data = panel_df,
            aes(
                x = log2FoldChange,
                y = plot_y,
                label = gene_symbol
            ),
            inherit.aes = FALSE,
            colour = "black",
            fontface = "bold",
            size = 4.5,
            box.padding = 0.8,
            point.padding = 0.7,
            force = 3,
            force_pull = 0.7,
            max.overlaps = Inf,
            max.iter = 20000,
            max.time = 10,
            min.segment.length = 0,
            segment.color = "grey55",
            segment.size = 0.3,
            seed = 123
        ) +

        # Label ZBTB2 and PBX2 in gold
        geom_text_repel(
            data = goi_df,
            aes(
                x = log2FoldChange,
                y = plot_y,
                label = gene_symbol
            ),
            inherit.aes = FALSE,
            colour = "#B8860B",
            fontface = "bold",
            size = 6,
            box.padding = 0.8,
            point.padding = 0.7,
            force = 3,
            force_pull = 0.7,
            max.overlaps = Inf,
            max.iter = 20000,
            max.time = 10,
            min.segment.length = 0,
            segment.color = "grey55",
            segment.size = 0.3,
            seed = 456
        ) +

        # Colour legend
        scale_colour_manual(
            name = NULL,
            values = plot_colours,
            breaks = names(plot_colours),
            labels = c(
                "Not significant",
                paste0("Upregulated in ", tp),
                paste0("Downregulated in ", tp)
            )
        ) +

        # Highlighting legend
        scale_shape_manual(
            name = NULL,
            values = c(
                "Top 20 heatmap genes" = 21,
                "ZBTB2 / PBX2" = 21
            ),
            breaks = c(
                "Top 20 heatmap genes",
                "ZBTB2 / PBX2"
            )
        ) +

        # Titles and labels
        labs(
            title = paste("K562:", comparison),
            subtitle = paste0(
                "Negative: higher expression in 0h | ",
                "Positive: higher expression in ", tp
            ),
            x = paste0(
                "Log2 fold change (", tp, " vs 0h)"
            ),
            y = expression(-log[10]("adjusted p-value"))
        ) +

        # Allow space for gene labels
        coord_cartesian(
            xlim = c(-x_limit, x_limit),
            ylim = c(0, y_limit * 1.15),
            clip = "off"
        ) +

        # Legend outside plotting panel
        guides(
            colour = guide_legend(
                order = 1,
                override.aes = list(
                    size = 5,
                    alpha = 1
                )
            ),
            shape = guide_legend(
                order = 2,
                override.aes = list(
                    fill = c("white", "#F0E442"),
                    colour = "black",
                    size = 5
                )
            )
        ) +

        theme_bw(base_size = 12) +

        theme(
            plot.title = element_text(
                face = "bold",
                size = 16
            ),
            plot.subtitle = element_text(
                size = 10,
                colour = "grey30"
            ),
            panel.grid.minor = element_blank(),
            legend.position = "bottom",
            legend.box = "horizontal",
            legend.justification = "center",
            legend.title = element_text(
                face = "bold",
                size = 12
            ),
            legend.text = element_text(size = 12),
            plot.margin = margin(15, 25, 12, 12)
        )

    # --------------------------------------------------------
    # 5. Save PNG and PDF
    # --------------------------------------------------------

    png_file <- file.path(
        output_dir,
        paste0("volcano_", comparison, ".png")
    )

    pdf_file <- file.path(
        output_dir,
        paste0("volcano_", comparison, ".pdf")
    )

    ggsave(
        png_file,
        plot = p,
        width = 14,
        height = 10,
        units = "in",
        dpi = 300,
        bg = "white",
        limitsize = FALSE
    )

    ggsave(
        pdf_file,
        plot = p,
        width = 14,
        height = 10,
        units = "in",
        bg = "white",
        limitsize = FALSE
    )

    cat("Saved:", png_file, "\n")
    cat("Saved:", pdf_file, "\n")
}

cat("\n====================================\n")
cat("ALL SEVEN VOLCANO PLOTS COMPLETED\n")
cat("====================================\n")
