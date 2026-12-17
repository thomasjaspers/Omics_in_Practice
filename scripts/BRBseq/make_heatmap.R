
library(data.table)

# ============================================================
# BRB-seq heatmap
# Includes ZBTB2 and PBX2
# ============================================================

# Paths
matrix_file <- "results/umi_counts.txt"

barcode_file <- "/scratch/Omics_in_practice/data/BRBseq/barcode_samples.tsv"

metadata_file <- "sample_metadata.tsv"

features_file <- "results/starsolo/Solo.out/Gene/raw/features.tsv"

output_dir <- "results/heatmap"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Genes of interest
interest_genes <- c("ZBTB2", "PBX2")

time_levels <- c("0h", "6h", "1d", "2d", "3d", "4d", "7d", "8d")

time_colors <- c(
    "0h" = "#0072B2",
    "6h" = "#E69F00",
    "1d" = "#009E73",
    "2d" = "#CC79A7",
    "3d" = "#D55E00",
    "4d" = "#56B4E9",
    "7d" = "#F0E442",
    "8d" = "#000000"
)

# ------------------------------------------------------------
# 1. Read count matrix
# ------------------------------------------------------------

cat("Loading count matrix...\n")

count_table <- fread(matrix_file)

feature_ids <- as.character(count_table[[1]])

barcode_cols <- names(count_table)[-1]

counts <- as.matrix(count_table[, ..barcode_cols])

storage.mode(counts) <- "numeric"

rownames(counts) <- feature_ids

# ------------------------------------------------------------
# 2. Match barcodes to sample metadata
# ------------------------------------------------------------

barcode_map <- fread(barcode_file)
metadata <- fread(metadata_file)

idx <- match(barcode_cols, barcode_map$Barcode)

if (anyNA(idx)) {
    stop("Could not match all barcodes.")
}

barcode_map <- barcode_map[idx]

idx_meta <- match(barcode_map$Sample, metadata$Sample)

if (anyNA(idx_meta)) {
    stop("Could not match all samples to metadata.")
}

barcode_map[, Timepoint := metadata$Timepoint[idx_meta]]
barcode_map[, Replicate := metadata$Replicate[idx_meta]]

# Order: 0h, 6h, 1d, etc.
barcode_map[, TimepointIndex := match(Timepoint, time_levels)]

ord <- order(barcode_map$TimepointIndex, barcode_map$Replicate)

counts <- counts[, ord, drop = FALSE]

barcode_map <- barcode_map[ord]

# ------------------------------------------------------------
# 3. Load gene annotations
# ------------------------------------------------------------

features <- fread(features_file, header = FALSE)

feature_idx <- match(rownames(counts), features[[1]])

if (anyNA(feature_idx)) {
    stop("Could not match all gene identifiers to features.tsv.")
}

gene_symbols <- as.character(features[[2]][feature_idx])

gene_symbols[is.na(gene_symbols)] <- ""

# ------------------------------------------------------------
# 4. Normalise expression
# ------------------------------------------------------------

cat("Normalising expression...\n")

library_sizes <- colSums(counts)

if (any(library_sizes == 0)) {
    stop("One or more samples have zero counts.")
}

cpm <- sweep(counts, 2, library_sizes, "/") * 1e6

log_cpm <- log2(cpm + 1)

gene_variance <- apply(log_cpm, 1, var)

# ------------------------------------------------------------
# 5. Select variable genes
# ------------------------------------------------------------

keep <- rowSums(cpm >= 1) >= 2 &
        is.finite(gene_variance) &
        gene_variance > 0

candidates <- which(keep)

if (length(candidates) == 0) {
    stop("No variable genes passed the expression filter.")
}

candidates <- candidates[
    order(gene_variance[candidates], decreasing = TRUE)
]

top_genes <- head(candidates, 40)

# Find genes of interest
interest_rows <- which(
    gene_symbols %in% interest_genes &
    rowSums(counts) > 0 &
    is.finite(gene_variance) &
    gene_variance > 0
)

for (gene in interest_genes) {
    if (!gene %in% gene_symbols) {
        warning(gene, " was not found in features.tsv.")
    } else if (!gene %in% gene_symbols[interest_rows]) {
        warning(gene, " was found but has no usable variation in this dataset.")
    }
}

# Combine top variable genes and genes of interest
selected_rows <- unique(c(top_genes, interest_rows))

cat("Variable genes selected:", length(top_genes), "\n")
cat("Genes of interest included:",
    paste(unique(gene_symbols[interest_rows]), collapse = ", "),
    "\n")
cat("Total heatmap genes:", length(selected_rows), "\n")

# ------------------------------------------------------------
# 6. Calculate row-wise Z-scores
# ------------------------------------------------------------

expression_selected <- log_cpm[selected_rows, , drop = FALSE]

zmat <- t(scale(t(expression_selected)))

zmat[!is.finite(zmat)] <- 0

# Gene labels
gene_labels <- paste0(
    gene_symbols[selected_rows],
    " [",
    feature_ids[selected_rows],
    "]"
)

is_interest <- gene_symbols[selected_rows] %in% interest_genes

gene_labels[is_interest] <- paste0(
    "* ",
    gene_labels[is_interest]
)

# Cluster genes, but retain treatment order for samples
row_order <- hclust(
    dist(zmat),
    method = "complete"
)$order

# Export normalised heatmap values
heatmap_export <- data.frame(
    Gene = gene_labels,
    zmat,
    check.names = FALSE
)

colnames(heatmap_export)[-1] <- paste0(
    "Sample_",
    barcode_map$Sample
)

fwrite(
    heatmap_export,
    file.path(output_dir, "heatmap_zscores.tsv"),
    sep = "\t"
)


# ------------------------------------------------------------
# 7. Draw improved heatmap
# ------------------------------------------------------------

heat_colors <- colorRampPalette(
    c("#2166AC", "white", "#B2182B")
)(101)

# Gene symbols for the left-hand labels
display_names <- gene_symbols[selected_rows]

# Fall back to Ensembl IDs when gene symbols are missing
missing_names <- is.na(display_names) | display_names == ""

display_names[missing_names] <- feature_ids[
    selected_rows[missing_names]
]

# Identify duplicate gene symbols
duplicate_names <- duplicated(display_names) |
                   duplicated(display_names, fromLast = TRUE)

# Add Ensembl IDs to duplicate labels
display_names[duplicate_names] <- paste0(
    display_names[duplicate_names],
    " (",
    feature_ids[selected_rows[duplicate_names]],
    ")"
)

# Highlight genes of interest
display_names[is_interest] <- paste0(
    "* ",
    display_names[is_interest]
)

# Apply hierarchical gene clustering
gene_axis_labels <- display_names[row_order]

# Sample labels: sample number + treatment time
sample_axis_labels <- paste0(
    "S",
    barcode_map$Sample,
    " (",
    barcode_map$Timepoint,
    ")"
)

draw_heatmap <- function() {

    # Two panels: main heatmap and colour scale
    layout(
        matrix(c(1, 2), nrow = 1),
        widths = c(12, 1)
    )

    # --------------------------------------------------------
    # Main heatmap
    # --------------------------------------------------------

    par(
        mar = c(12, 20, 4, 1),
        xpd = NA
    )

    image(
        x = seq_len(ncol(zmat)),
        y = seq_len(nrow(zmat)),
        z = t(zmat[row_order, , drop = FALSE]),
        col = heat_colors,
        zlim = c(-2.5, 2.5),
        axes = FALSE,
        xlab = "",
        ylab = "",
        useRaster = TRUE
    )

    # Bottom: sample number and treatment time
    axis(
        side = 1,
        at = seq_len(ncol(zmat)),
        labels = sample_axis_labels,
        las = 2,
        cex.axis = 0.75
    )

    # Left: actual gene symbols
    axis(
        side = 2,
        at = seq_len(nrow(zmat)),
        labels = gene_axis_labels,
        las = 2,
        cex.axis = 0.70
    )

    box()

    title(
        main = "K562 drug-treatment time course",
        line = 1.5,
        cex.main = 1.3
    )

    mtext(
        "Samples (sample number and treatment time)",
        side = 1,
        line = 9.5,
        cex = 0.9
    )

    mtext(
        "Genes",
        side = 2,
        line = 17,
        cex = 0.9
    )

    # --------------------------------------------------------
    # Colour scale on the right
    # --------------------------------------------------------

    par(
        mar = c(12, 0.5, 4, 5),
        xpd = NA
    )

    z_values <- seq(-2.5, 2.5, length.out = 101)

    image(
        x = 1,
        y = z_values,
        z = matrix(z_values, nrow = 1),
        col = heat_colors,
        zlim = c(-2.5, 2.5),
        axes = FALSE,
        xlab = "",
        ylab = "",
        useRaster = TRUE
    )

    axis(
        side = 4,
        at = c(-2, -1, 0, 1, 2),
        las = 1,
        cex.axis = 0.8
    )

    mtext(
        "Row Z-score",
        side = 4,
        line = 3
    )
}

# ------------------------------------------------------------
# 8. Save PNG
# ------------------------------------------------------------

png(
    file.path(output_dir, "heatmap.png"),
    width = 3600,
    height = 3200,
    res = 300
)

draw_heatmap()
dev.off()

# ------------------------------------------------------------
# 9. Save PDF
# ------------------------------------------------------------

pdf(
    file.path(output_dir, "heatmap.pdf"),
    width = 12,
    height = 11
)

draw_heatmap()
dev.off()

cat("\nHeatmap completed successfully.\n")
cat("Output directory:", output_dir, "\n")

