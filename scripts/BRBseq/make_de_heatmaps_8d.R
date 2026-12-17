# ============================================================
# K562 BRB-seq: Heatmaps of top differentially expressed genes
# Comparison: 8d vs 0h
# Genes of interest: ZBTB2 and PBX2
# ============================================================

.libPaths(c(file.path(Sys.getenv("HOME"), "R/library"), .libPaths()))

suppressPackageStartupMessages(library(DESeq2))
suppressPackageStartupMessages(library(data.table))

# ------------------------------------------------------------
# 1. Settings
# ------------------------------------------------------------

matrix_file <- "results/umi_counts.txt"
barcode_file <- "/scratch/Omics_in_practice/data/BRBseq/barcode_samples.tsv"
metadata_file <- "sample_metadata.tsv"
deseq_file <- "results/volcano/DESeq2_8d_vs_0h.tsv"

output_dir <- "results/heatmap_8d_panel"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

goi <- c("ZBTB2", "PBX2")

top_n <- 20
padj_cutoff <- 0.05
lfc_cutoff <- 1

time_levels <- c("0h", "6h", "1d", "2d", "3d", "4d", "7d", "8d")

# ------------------------------------------------------------
# 2. Load raw count matrix
# ------------------------------------------------------------

cat("Loading count matrix...\n")

count_table <- fread(matrix_file)

feature_ids <- as.character(count_table[[1]])
barcode_cols <- names(count_table)[-1]

if (anyDuplicated(feature_ids)) {
    stop("Duplicate feature IDs in count matrix.")
}

counts <- as.matrix(count_table[, ..barcode_cols])
storage.mode(counts) <- "numeric"

if (anyNA(counts) || any(!is.finite(counts)) || any(counts < 0)) {
    stop("Invalid values in count matrix.")
}

if (any(abs(counts - round(counts)) > 1e-8)) {
    stop("Count matrix contains non-integer values.")
}

counts <- round(counts)
storage.mode(counts) <- "integer"
rownames(counts) <- feature_ids

# ------------------------------------------------------------
# 3. Match barcodes and metadata
# ------------------------------------------------------------

cat("Matching samples...\n")

barcode_map <- fread(barcode_file)
metadata <- fread(metadata_file)

metadata[, Sample := as.integer(Sample)]
metadata[, Replicate := as.integer(Replicate)]

idx <- match(barcode_cols, barcode_map$Barcode)

if (anyNA(idx)) {
    stop("Some barcodes are missing from barcode_samples.tsv.")
}

sample_ids <- as.integer(barcode_map$Sample[idx])
meta_idx <- match(sample_ids, metadata$Sample)

if (anyNA(meta_idx)) {
    stop("Some samples are missing from metadata.")
}

sample_info <- metadata[meta_idx]

sample_info[, Timepoint := factor(
    as.character(Timepoint),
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

cat("\nSamples per timepoint:\n")
print(table(sample_info$Timepoint))

if (any(table(sample_info$Timepoint) != 3)) {
    stop("Expected three samples per timepoint.")
}

# ------------------------------------------------------------
# 4. Calculate DESeq2 normalised counts
# ------------------------------------------------------------

cat("\nCalculating DESeq2 size factors...\n")

coldata <- data.frame(
    Timepoint = sample_info$Timepoint,
    row.names = sample_labels
)

dds <- DESeqDataSetFromMatrix(
    countData = counts,
    colData = coldata,
    design = ~ Timepoint
)

# Use the same filtering criterion as the DESeq2 analysis
keep <- rowSums(counts(dds) >= 10) >= 3
dds <- dds[keep, ]

dds <- estimateSizeFactors(dds)

normalised_counts <- counts(dds, normalized = TRUE)

cat("Genes available after filtering:", nrow(dds), "\n")

# ------------------------------------------------------------
# 5. Select top 20 DE genes and add genes of interest
# ------------------------------------------------------------

cat("\nSelecting genes from 8d vs 0h results...\n")

res <- fread(deseq_file)

required_columns <- c(
    "feature_id", "gene_symbol", "baseMean",
    "log2FoldChange", "padj"
)

if (!all(required_columns %in% names(res))) {
    stop("Missing required columns in DESeq2 results.")
}

sig <- res[
    !is.na(padj) &
    padj < padj_cutoff &
    abs(log2FoldChange) >= lfc_cutoff &
    !is.na(gene_symbol) &
    gene_symbol != ""
]

# Rank by adjusted p-value, then absolute fold change
sig <- sig[order(padj, -abs(log2FoldChange))]

# Keep only one entry per gene symbol
sig <- sig[!duplicated(gene_symbol)]

if (nrow(sig) < top_n) {
    stop("Fewer than 20 significant genes available.")
}

top_genes <- sig[1:top_n]

# Retrieve ZBTB2 and PBX2 regardless of significance
goi_rows <- res[
    gene_symbol %in% goi &
    !is.na(gene_symbol)
]

missing_goi <- setdiff(goi, unique(goi_rows$gene_symbol))

if (length(missing_goi) > 0) {
    stop(
        "Genes of interest not found: ",
        paste(missing_goi, collapse = ", ")
    )
}

selected <- rbindlist(
    list(top_genes, goi_rows),
    use.names = TRUE,
    fill = TRUE
)

selected <- selected[!duplicated(feature_id)]

selected[, panel_reason := ifelse(
    gene_symbol %in% goi,
    "Gene of interest",
    "Top 20 DE"
)]

selected[, panel_order := seq_len(.N)]

# Add Ensembl ID if a gene symbol occurs more than once
selected[, gene_label := as.character(gene_symbol)]

duplicates <- selected[
    , .N, by = gene_label
][N > 1, gene_label]

selected[
    gene_label %in% duplicates,
    gene_label := paste0(gene_label, " [", feature_id, "]")
]

cat("\nSelected genes:\n")

print(selected[, .(
    gene_label,
    panel_reason,
    log2FoldChange,
    padj
)])

cat("\nTotal genes:", nrow(selected), "\n")

# ------------------------------------------------------------
# 6. Extract expression values
# ------------------------------------------------------------

missing_features <- setdiff(
    selected$feature_id,
    rownames(normalised_counts)
)

if (length(missing_features) > 0) {
    stop(
        "Selected genes missing from normalised count matrix: ",
        paste(missing_features, collapse = ", ")
    )
}

expression <- normalised_counts[
    selected$feature_id,
    ,
    drop = FALSE
]

rownames(expression) <- selected$gene_label

# Log2 normalised counts
log_expression <- log2(expression + 1)

# Row-wise Z-score
z_expression <- t(scale(t(log_expression)))

# Handle genes with zero variance
z_expression[!is.finite(z_expression)] <- 0

# ------------------------------------------------------------
# 7. Export gene list and expression tables
# ------------------------------------------------------------

write_expression_table <- function(mat, filename) {

    out <- data.table(Gene = rownames(mat))

    for (j in seq_len(ncol(mat))) {
        set(
            out,
            j = colnames(mat)[j],
            value = as.numeric(mat[, j])
        )
    }

    fwrite(
        out,
        file.path(output_dir, filename),
        sep = "\t"
    )
}

fwrite(
    selected[, .(
        panel_order,
        gene_symbol,
        gene_label,
        feature_id,
        panel_reason,
        baseMean,
        log2FoldChange,
        padj
    )],
    file.path(output_dir, "selected_genes.tsv"),
    sep = "\t"
)

write_expression_table(
    expression,
    "normalised_counts.tsv"
)

write_expression_table(
    log_expression,
    "log2_normalised_counts.tsv"
)

write_expression_table(
    z_expression,
    "heatmap_zscores.tsv"
)

# ------------------------------------------------------------
# 8. Heatmap drawing function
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

    label_cols <- ifelse(
        selected$gene_symbol %in% goi,
        "#B8860B",
        "black"
    )

    row_labels <- ifelse(
        selected$gene_symbol %in% goi,
        paste0("[GOI] ", selected$gene_label),
        selected$gene_label
    )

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
            xlim = c(0.5, ncol(mat) + 0.5),
            ylim = c(0.5, nrow(mat) + 0.5),
            useRaster = TRUE
        )

        # Separate the eight timepoint groups
        abline(
            v = seq(3.5, ncol(mat) - 0.5, by = 3),
            col = "grey35",
            lty = 2,
            lwd = 0.8
        )

        axis(
            1,
            at = seq_len(ncol(mat)),
            labels = colnames(mat),
            las = 2,
            cex.axis = 0.7
        )

        # Draw gene labels individually to allow different colours
        axis(
            2,
            at = seq_len(nrow(mat)),
            labels = FALSE,
            tick = TRUE
        )

        # Ordinary genes: black labels
        non_goi_idx <- which(!selected$gene_symbol %in% goi)

        text(
            x = 0.2,
            y = non_goi_idx,
            labels = row_labels[non_goi_idx],
            adj = 1,
            col = "black",
            cex = 0.85,
            xpd = NA
        )

        # Genes of interest: bold gold labels
        goi_idx <- which(selected$gene_symbol %in% goi)

        text(
            x = 0.2,
            y = goi_idx,
            labels = row_labels[goi_idx],
            adj = 1,
            col = "#B8860B",
            font = 2,
            cex = 0.95,
            xpd = NA
        )

        box()

        title(
            main = main_title,
            cex.main = 1.25
        )

        mtext(
            "Gold labels = genes of interest",
            side = 3,
            line = 0.2,
            adj = 1,
            col = "#B8860B",
            cex = 0.8
        )

        mtext(
            "Samples ordered by treatment timepoint",
            side = 1,
            line = 9,
            cex = 0.85
        )

        # Colour scale
        par(mar = c(11, 1, 4, 6))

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
            ylab = "",
            xlim = c(0.5, 1.5),
            ylim = zlim
        )

        axis(
            4,
            at = pretty(zlim, n = 5),
            las = 1,
            cex.axis = 0.8
        )

        axis(
            4,
            at = pretty(zlim, n = 5),
            las = 1,
            cex.axis = 0.85,
            tck = -0.03
        )

        mtext(
            legend_title,
            side = 4,
            line = 3,
            cex = 0.85
        )
    }

    png(
        file.path(output_dir, png_file),
        width = 4200,
        height = 2000,
        res = 300
    )

    plot_heatmap()
    dev.off()

    pdf(
        file.path(output_dir, pdf_file),
        width = 14,
        height = 7
    )

    plot_heatmap()
    dev.off()
}

# ------------------------------------------------------------
# 9. Heatmap 1: relative expression (Z-score)
# ------------------------------------------------------------

z_palette <- colorRampPalette(
    c("#2166AC", "white", "#B2182B")
)(101)

draw_heatmap(
    mat = z_expression,
    main_title = "Top DE genes + ZBTB2 and PBX2: relative expression",
    png_file = "heatmap_zscore.png",
    pdf_file = "heatmap_zscore.pdf",
    palette = z_palette,
    zlim = c(-2, 2),
    legend_title = "Row Z-score"
)

# ------------------------------------------------------------
# 10. Heatmap 2: normalised expression
# ------------------------------------------------------------

expression_palette <- colorRampPalette(
    c("#FFFFFF", "#FEE08B", "#F46D43", "#A50026")
)(101)

expression_limits <- range(
    log_expression,
    finite = TRUE
)

if (diff(expression_limits) == 0) {
    expression_limits <- expression_limits + c(-0.5, 0.5)
}

draw_heatmap(
    mat = log_expression,
    main_title = "Top DE genes + ZBTB2 and PBX2: normalised expression",
    png_file = "heatmap_normalised_counts.png",
    pdf_file = "heatmap_normalised_counts.pdf",
    palette = expression_palette,
    zlim = expression_limits,
    legend_title = "log2(normalised count + 1)"
)

# ------------------------------------------------------------
# 11. Finished
# ------------------------------------------------------------

cat("\n====================================\n")
cat("BOTH HEATMAPS COMPLETED\n")
cat("====================================\n")

cat("Genes included:", nrow(selected), "\n")
cat("Output directory:", output_dir, "\n")
