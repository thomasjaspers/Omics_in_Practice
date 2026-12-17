library(data.table)

# ============================================================
# K562 BRB-seq: two-gene heatmaps
# Genes of interest: ZBTB2 and PBX2
# ============================================================

matrix_file <- "results/umi_counts.txt"
barcode_file <- "/scratch/Omics_in_practice/data/BRBseq/barcode_samples.tsv"
metadata_file <- "sample_metadata.tsv"
features_file <- "results/starsolo/Solo.out/Gene/raw/features.tsv"

output_dir <- "results/heatmap_two_genes"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

goi <- c("ZBTB2", "PBX2")

time_levels <- c("0h", "6h", "1d", "2d", "3d", "4d", "7d", "8d")

# ------------------------------------------------------------
# 1. Load count matrix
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

metadata[, Sample := as.integer(Sample)]
metadata[, Replicate := as.integer(Replicate)]

idx <- match(barcode_cols, barcode_map$Barcode)

if (anyNA(idx)) {
    stop("Some count matrix barcodes are missing from barcode_samples.tsv.")
}

sample_ids <- as.integer(barcode_map$Sample[idx])
meta_idx <- match(sample_ids, metadata$Sample)

if (anyNA(meta_idx)) {
    stop("Some samples are missing from sample_metadata.tsv.")
}

sample_info <- metadata[meta_idx]

sample_info[, Timepoint := factor(
    Timepoint,
    levels = time_levels
)]

ord <- order(
    match(as.character(sample_info$Timepoint), time_levels),
    sample_info$Replicate
)

counts <- counts[, ord, drop = FALSE]
sample_info <- sample_info[ord]

sample_labels <- paste0(
    "S", sample_info$Sample,
    " (", sample_info$Timepoint, ")"
)

colnames(counts) <- sample_labels

# ------------------------------------------------------------
# 3. Match gene symbols to Ensembl identifiers
# ------------------------------------------------------------

features <- fread(features_file, header = FALSE)

feature_symbols <- as.character(
    features[[2]][match(feature_ids, features[[1]])]
)

gene_rows <- unlist(
    lapply(goi, function(g) {
        which(!is.na(feature_symbols) & feature_symbols == g)
    })
)

found_genes <- unique(feature_symbols[gene_rows])
missing_genes <- setdiff(goi, found_genes)

if (length(missing_genes) > 0) {
    stop(
        "Genes not found in features.tsv: ",
        paste(missing_genes, collapse = ", ")
    )
}

gene_rows <- gene_rows[
    order(match(feature_symbols[gene_rows], goi))
]

gene_names <- feature_symbols[gene_rows]

# Add Ensembl IDs if a symbol occurs more than once
for (g in unique(gene_names)) {
    rows <- which(gene_names == g)

    if (length(rows) > 1) {
        gene_names[rows] <- paste0(
            g, " [", feature_ids[gene_rows[rows]], "]"
        )
    }
}

cat("Genes included:\n")
print(gene_names)

# ------------------------------------------------------------
# 4. Normalise for library size
# ------------------------------------------------------------

library_sizes <- colSums(counts)

if (any(library_sizes == 0)) {
    stop("One or more samples have zero library size.")
}

cpm <- sweep(
    counts,
    2,
    library_sizes,
    "/"
) * 1e6

# Log2 CPM expression, without row-wise standardisation
expression <- log2(cpm[gene_rows, , drop = FALSE] + 1)

rownames(expression) <- gene_names

# Row-wise Z-scores for the relative-expression heatmap
z_expression <- t(scale(t(expression)))
z_expression[!is.finite(z_expression)] <- 0

# Export normalised expression values
expression_table <- data.table(Gene = gene_names)

for (j in seq_len(ncol(expression))) {
    set(
        expression_table,
        j = colnames(expression)[j],
        value = as.numeric(expression[, j])
    )
}

fwrite(
    expression_table,
    file.path(output_dir, "two_gene_expression.tsv"),
    sep = "\t"
)

# ------------------------------------------------------------
# 5. Heatmap drawing function
# ------------------------------------------------------------

draw_heatmap <- function(
    mat,
    main_title,
    png_file,
    pdf_file,
    palette,
    zlim,
    legend_title
) {

    plot_heatmap <- function() {

        layout(
            matrix(c(1, 2), nrow = 1),
            widths = c(12, 2)
        )

        # Main heatmap
        par(mar = c(11, 12, 4, 1))

        image(
            x = seq_len(ncol(mat)),
            y = seq_len(nrow(mat)),
            z = t(mat),
            col = palette,
            zlim = zlim,
            axes = FALSE,
            xlab = "",
            ylab = "",
            useRaster = TRUE
        )

        axis(
            1,
            at = seq_len(ncol(mat)),
            labels = sample_labels,
            las = 2,
            cex.axis = 0.7
        )

        axis(
            2,
            at = seq_len(nrow(mat)),
            labels = rownames(mat),
            las = 1,
            cex.axis = 1
        )

        box()

        title(
            main = main_title,
            cex.main = 1.3
        )

        mtext(
            "Samples ordered by treatment timepoint",
            side = 1,
            line = 9,
            cex = 0.85
        )

        # Colour scale
        par(mar = c(11, 0.5, 4, 4))

        legend_values <- seq(
            zlim[1],
            zlim[2],
            length.out = 101
        )

        image(
            x = 1,
            y = legend_values,
            z = matrix(legend_values, nrow = 1),
            col = palette,
            zlim = zlim,
            axes = FALSE,
            xlab = "",
            ylab = ""
        )

        axis(
            4,
            at = pretty(zlim, n = 5),
            las = 1,
            cex.axis = 0.8
        )

        mtext(
            legend_title,
            side = 4,
            line = 2
        )
    }

    png(
        file.path(output_dir, png_file),
        width = 3600,
        height = 1400,
        res = 300
    )

    plot_heatmap()
    dev.off()

    pdf(
        file.path(output_dir, pdf_file),
        width = 12,
        height = 5
    )

    plot_heatmap()
    dev.off()
}

# ------------------------------------------------------------
# 6. Heatmap 1: relative expression (Z-score)
# ------------------------------------------------------------

z_palette <- colorRampPalette(
    c("#2166AC", "white", "#B2182B")
)(101)

draw_heatmap(
    mat = z_expression,
    main_title = "ZBTB2 and PBX2: relative expression",
    png_file = "heatmap_two_genes_zscore.png",
    pdf_file = "heatmap_two_genes_zscore.pdf",
    palette = z_palette,
    zlim = c(-2, 2),
    legend_title = "Row Z-score"
)

# ------------------------------------------------------------
# 7. Heatmap 2: normalised expression (no Z-score)
# ------------------------------------------------------------

expression_palette <- colorRampPalette(
    c("#FFFFFF", "#FEE08B", "#F46D43", "#A50026")
)(101)

expression_limits <- range(expression, finite = TRUE)

if (diff(expression_limits) == 0) {
    expression_limits <- expression_limits + c(-0.5, 0.5)
}

draw_heatmap(
    mat = expression,
    main_title = "ZBTB2 and PBX2: normalised expression",
    png_file = "heatmap_two_genes_expression.png",
    pdf_file = "heatmap_two_genes_expression.pdf",
    palette = expression_palette,
    zlim = expression_limits,
    legend_title = "log2(CPM + 1)"
)

cat("\nBoth two-gene heatmaps completed.\n")
cat("Output:", output_dir, "\n")
