
# ============================================================
# BRB-seq: Principal Component Analysis (PCA)
# Project: Omics in Practice
#
# Input:
#   results/umi_counts.txt
#   /scratch/Omics_in_practice/data/BRBseq/barcode_samples.tsv
#
# Output:
#   results/pca/pca_samples.png
#   results/pca/pca_samples.pdf
#   results/pca/pca_screeplot.png
#   results/pca/pca_screeplot.pdf
#   results/pca/pca_coordinates.tsv
#   results/pca/pca_variance_explained.tsv
#   results/pca/top_variable_genes.tsv
# ============================================================

library(data.table)

# ------------------------------------------------------------
# 1. Define input and output paths
# ------------------------------------------------------------

matrix_file <- "results/umi_counts.txt"

barcode_file <- "/scratch/Omics_in_practice/data/BRBseq/barcode_samples.tsv"

output_dir <- "results/pca"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Number of most variable genes to use for PCA
n_top_variable <- 500

# ------------------------------------------------------------
# 2. Load gene-count matrix
# ------------------------------------------------------------

cat("Loading gene-count matrix...\n")

count_table <- fread(
    matrix_file,
    check.names = FALSE
)

if (names(count_table)[1] != "feature_id") {
    stop("First column must be named feature_id.")
}

feature_ids <- as.character(count_table[[1]])

barcode_cols <- names(count_table)[-1]

counts <- as.matrix(count_table[, ..barcode_cols])

storage.mode(counts) <- "numeric"

if (anyNA(counts) || any(!is.finite(counts)) || any(counts < 0)) {
    stop("Count matrix contains invalid values.")
}

cat("Number of genes:", nrow(counts), "\n")
cat("Number of samples:", ncol(counts), "\n")

# ------------------------------------------------------------
# 3. Load barcode-to-sample mapping
# ------------------------------------------------------------

cat("Loading barcode mapping...\n")

sample_map <- fread(barcode_file)

if (!all(c("Barcode", "Sample") %in% names(sample_map))) {
    stop("Barcode mapping must contain Barcode and Sample columns.")
}

if (anyDuplicated(sample_map$Barcode)) {
    stop("Duplicate barcodes found in sample mapping.")
}

sample_map[, Sample := as.integer(Sample)]

if (anyNA(sample_map$Sample) || anyDuplicated(sample_map$Sample)) {
    stop("Sample IDs must be valid and unique.")
}

# Match count matrix columns to the barcode mapping
map_idx <- match(barcode_cols, sample_map$Barcode)

if (anyNA(map_idx)) {
    stop("Some count matrix barcodes are missing from barcode_samples.tsv.")
}

if (length(setdiff(sample_map$Barcode, barcode_cols)) > 0) {
    stop("Some mapped barcodes are missing from the count matrix.")
}

sample_map <- sample_map[map_idx]

# Sort samples by numerical sample ID
sample_order <- order(sample_map$Sample)

counts <- counts[, sample_order, drop = FALSE]
sample_map <- sample_map[sample_order]

# Rename columns to sample IDs
sample_names <- paste0("Sample_", sample_map$Sample)

colnames(counts) <- sample_names
rownames(counts) <- feature_ids

cat("Successfully matched all barcodes to samples.\n")

# ------------------------------------------------------------
# 4. Normalise for library size
# ------------------------------------------------------------

cat("Normalising counts...\n")

library_sizes <- colSums(counts)

if (any(library_sizes == 0)) {
    stop("One or more samples have zero total counts.")
}

# Convert raw counts to counts per million (CPM)
cpm <- sweep(
    counts,
    2,
    library_sizes,
    FUN = "/"
) * 1e6

# Log2 transformation
log_cpm <- log2(cpm + 1)

# ------------------------------------------------------------
# 5. Filter low-expression genes
# ------------------------------------------------------------

cat("Filtering low-expression genes...\n")

# Retain genes with at least 1 CPM in at least 2 samples
keep_genes <- rowSums(cpm >= 1) >= 2

log_cpm <- log_cpm[keep_genes, , drop = FALSE]

cat("Genes retained after filtering:", nrow(log_cpm), "\n")

# ------------------------------------------------------------
# 6. Select the most variable genes
# ------------------------------------------------------------

cat("Selecting most variable genes...\n")

gene_variance <- apply(log_cpm, 1, var)

# Exclude genes with zero or invalid variance
variable_genes <- which(
    is.finite(gene_variance) & gene_variance > 0
)

if (length(variable_genes) < 2) {
    stop("Not enough variable genes for PCA.")
}

# Select up to 500 most variable genes
n_selected <- min(
    n_top_variable,
    length(variable_genes)
)

top_genes <- variable_genes[
    order(
        gene_variance[variable_genes],
        decreasing = TRUE
    )[seq_len(n_selected)]
]

pca_input <- log_cpm[top_genes, , drop = FALSE]

cat("Genes used for PCA:", nrow(pca_input), "\n")

# ------------------------------------------------------------
# 7. Perform PCA
# ------------------------------------------------------------

cat("Performing PCA...\n")

# Samples must be rows and genes must be columns
pca <- prcomp(
    t(pca_input),
    center = TRUE,
    scale. = FALSE
)

# Calculate percentage of variance explained
variance_explained <- (
    pca$sdev^2 / sum(pca$sdev^2)
) * 100

cumulative_variance <- cumsum(variance_explained)

# ------------------------------------------------------------
# 8. Save PCA coordinates
# ------------------------------------------------------------

coordinates <- data.table(
    Sample = sample_names,
    Barcode = sample_map$Barcode,
    LibrarySize = library_sizes,
    PC1 = pca$x[, 1],
    PC2 = pca$x[, 2]
)

fwrite(
    coordinates,
    file.path(output_dir, "pca_coordinates.tsv"),
    sep = "\t"
)

# Save variance explained
variance_table <- data.table(
    Principal_Component = paste0(
        "PC",
        seq_along(variance_explained)
    ),
    Variance_Explained_Percent = variance_explained,
    Cumulative_Variance_Percent = cumulative_variance
)

fwrite(
    variance_table,
    file.path(output_dir, "pca_variance_explained.tsv"),
    sep = "\t"
)

# Save the selected genes
top_gene_table <- data.table(
    feature_id = feature_ids[top_genes],
    variance = gene_variance[top_genes]
)

fwrite(
    top_gene_table,
    file.path(output_dir, "top_variable_genes.tsv"),
    sep = "\t"
)

# ------------------------------------------------------------
# 9. Create PCA scatter plot
# ------------------------------------------------------------

cat("Creating PCA scatter plot...\n")

scores <- pca$x

pc1_percent <- variance_explained[1]
pc2_percent <- variance_explained[2]

plot_pca <- function() {

    par(
        mar = c(5, 5, 4, 2),
        las = 1
    )

    x_range <- range(scores[, 1])
    y_range <- range(scores[, 2])

    x_padding <- max(diff(x_range) * 0.12, 0.1)
    y_padding <- max(diff(y_range) * 0.12, 0.1)

    plot(
        scores[, 1],
        scores[, 2],
        type = "n",
        xlim = x_range + c(-x_padding, x_padding),
        ylim = y_range + c(-y_padding, y_padding),
        xlab = sprintf(
            "PC1 (%.1f%% variance explained)",
            pc1_percent
        ),
        ylab = sprintf(
            "PC2 (%.1f%% variance explained)",
            pc2_percent
        ),
        main = "PCA of BRB-seq samples",
        cex.lab = 1.2,
        cex.main = 1.4
    )

    grid(
        col = "grey85",
        lty = "dotted"
    )

    points(
        scores[, 1],
        scores[, 2],
        pch = 21,
        bg = "steelblue",
        col = "black",
        cex = 1.4
    )

    # Label individual samples
    text(
        scores[, 1],
        scores[, 2],
        labels = paste0("S", sample_map$Sample),
        pos = 3,
        offset = 0.6,
        cex = 0.85
    )

    abline(
        h = 0,
        v = 0,
        col = "grey75",
        lty = 2
    )

    mtext(
        paste(
            "log2(CPM + 1) | Top",
            n_selected,
            "most variable genes | 24 samples"
        ),
        side = 3,
        line = 0.3,
        cex = 0.85
    )
}

# Save high-resolution PNG
png(
    file.path(output_dir, "pca_samples.png"),
    width = 2400,
    height = 2000,
    res = 300
)

plot_pca()

dev.off()

# Save vector PDF
pdf(
    file.path(output_dir, "pca_samples.pdf"),
    width = 10,
    height = 8
)

plot_pca()

dev.off()

# ------------------------------------------------------------
# 10. Create scree plot
# ------------------------------------------------------------

cat("Creating scree plot...\n")

n_pc <- min(10, length(variance_explained))

png(
    file.path(output_dir, "pca_screeplot.png"),
    width = 2000,
    height = 1600,
    res = 300
)

par(mar = c(5, 5, 4, 2))

barplot(
    variance_explained[seq_len(n_pc)],
    names.arg = paste0("PC", seq_len(n_pc)),
    xlab = "Principal component",
    ylab = "Variance explained (%)",
    main = "PCA scree plot",
    col = "steelblue",
    border = "black",
    ylim = c(0, max(variance_explained[seq_len(n_pc)]) * 1.2)
)

dev.off()

pdf(
    file.path(output_dir, "pca_screeplot.pdf"),
    width = 9,
    height = 7
)

par(mar = c(5, 5, 4, 2))

barplot(
    variance_explained[seq_len(n_pc)],
    names.arg = paste0("PC", seq_len(n_pc)),
    xlab = "Principal component",
    ylab = "Variance explained (%)",
    main = "PCA scree plot",
    col = "steelblue",
    border = "black",
    ylim = c(0, max(variance_explained[seq_len(n_pc)]) * 1.2)
)

dev.off()

# ------------------------------------------------------------
# 11. Print summary
# ------------------------------------------------------------

cat("\n====================================\n")
cat("PCA COMPLETED SUCCESSFULLY\n")
cat("====================================\n")

cat("Number of samples:", ncol(counts), "\n")
cat("Genes used:", n_selected, "\n")

cat(
    sprintf("PC1 explains %.2f%% of variance\n", pc1_percent)
)

cat(
    sprintf("PC2 explains %.2f%% of variance\n", pc2_percent)
)

cat(
    sprintf(
        "PC1 + PC2 explain %.2f%% of variance\n",
        pc1_percent + pc2_percent
    )
)

cat("\nOutput directory:", output_dir, "\n")

cat("====================================\n")
