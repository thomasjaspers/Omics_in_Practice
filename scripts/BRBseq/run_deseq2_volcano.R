
# ============================================================
# K562 BRB-seq: Differential expression and volcano plots
# Genes of interest: ZBTB2 and PBX2
# Reference: 0h
# ============================================================

.libPaths(c(file.path(Sys.getenv("HOME"), "R/library"), .libPaths()))

library(DESeq2)
library(data.table)

# ------------------------------------------------------------
# 1. Settings
# ------------------------------------------------------------

matrix_file <- "results/umi_counts.txt"
barcode_file <- "/scratch/Omics_in_practice/data/BRBseq/barcode_samples.tsv"
metadata_file <- "sample_metadata.tsv"
features_file <- "results/starsolo/Solo.out/Gene/raw/features.tsv"

output_dir <- "results/volcano"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

timepoints <- c("0h", "6h", "1d", "2d", "3d", "4d", "7d", "8d")

genes_of_interest <- c("ZBTB2", "PBX2")


# Load the genes selected for the 8d heatmaps
heatmap_gene_file <- "results/heatmap_8d_panel/selected_genes.tsv"

if (!file.exists(heatmap_gene_file)) {
    stop("Heatmap gene list not found.")
}

heatmap_gene_table <- fread(heatmap_gene_file)

heatmap_genes <- unique(as.character(
    heatmap_gene_table$gene_symbol
))

heatmap_genes <- heatmap_genes[
    !is.na(heatmap_genes) & heatmap_genes != ""
]

heatmap_de_genes <- setdiff(heatmap_genes, genes_of_interest)

if (length(heatmap_de_genes) != 20) {
    stop("Expected 20 DE genes, found: ", length(heatmap_de_genes))
}

cat("Loaded", length(heatmap_de_genes), "DE genes for highlighting.\n")

# TRUE if the three biological replicates are matched
# across all eight timepoints.
#
# FALSE if the three biological replicates are independent
# samples at each timepoint.
use_replicate_block <- FALSE

# Volcano plot thresholds
padj_cutoff <- 0.05
lfc_cutoff <- 1

# ------------------------------------------------------------
# 2. Load raw UMI counts
# ------------------------------------------------------------

cat("Loading UMI count matrix...\n")

count_table <- fread(matrix_file)

feature_ids <- as.character(count_table[[1]])
barcode_columns <- names(count_table)[-1]

counts <- as.matrix(count_table[, ..barcode_columns])

storage.mode(counts) <- "numeric"

if (anyNA(counts) || any(!is.finite(counts)) || any(counts < 0)) {
    stop("Count matrix contains invalid values.")
}

if (any(abs(counts - round(counts)) > 1e-8)) {
    stop("Count matrix contains non-integer values.")
}

counts <- round(counts)
storage.mode(counts) <- "integer"

rownames(counts) <- feature_ids

# ------------------------------------------------------------
# 3. Match barcodes and sample metadata
# ------------------------------------------------------------

cat("Matching samples...\n")

barcode_map <- fread(barcode_file)
metadata <- fread(metadata_file)

metadata[, Sample := as.integer(Sample)]
metadata[, Replicate := as.integer(Replicate)]

metadata[, Timepoint := factor(
    Timepoint,
    levels = timepoints
)]

if (anyDuplicated(barcode_map$Barcode) ||
    anyDuplicated(metadata$Sample)) {
    stop("Duplicate barcode or sample identifiers found.")
}

idx <- match(barcode_columns, barcode_map$Barcode)

if (anyNA(idx)) {
    stop("Some count matrix barcodes are missing from the barcode mapping.")
}

sample_ids <- as.integer(barcode_map$Sample[idx])

meta_idx <- match(sample_ids, metadata$Sample)

if (anyNA(meta_idx)) {
    stop("Some samples are missing from sample_metadata.tsv.")
}

sample_info <- metadata[meta_idx]

# Order samples by timepoint and replicate
ord <- order(
    match(as.character(sample_info$Timepoint), timepoints),
    sample_info$Replicate
)

counts <- counts[, ord, drop = FALSE]
sample_info <- sample_info[ord]

sample_names <- paste0("Sample_", sample_info$Sample)

colnames(counts) <- sample_names

coldata <- data.frame(
    Timepoint = factor(
        as.character(sample_info$Timepoint),
        levels = timepoints
    ),
    Replicate = factor(sample_info$Replicate),
    row.names = sample_names
)

# Verify experimental design
print(table(coldata$Timepoint, coldata$Replicate))

if (any(table(coldata$Timepoint) != 3)) {
    stop("Expected three biological replicates per timepoint.")
}

# ------------------------------------------------------------
# 4. Define experimental design
# ------------------------------------------------------------

if (use_replicate_block) {
    design_formula <- ~ Replicate + Timepoint
    cat("Using matched biological replicate design.\n")
} else {
    design_formula <- ~ Timepoint
    cat("Using independent biological replicate design.\n")
}

design_matrix <- model.matrix(
    design_formula,
    data = coldata
)

if (qr(design_matrix)$rank < ncol(design_matrix)) {
    stop("Experimental design is not full rank.")
}

# ------------------------------------------------------------
# 5. Create DESeq2 dataset
# ------------------------------------------------------------

cat("Preparing DESeq2...\n")

dds <- DESeqDataSetFromMatrix(
    countData = counts,
    colData = coldata,
    design = design_formula
)

# Remove genes with very low counts
keep <- rowSums(counts(dds) >= 10) >= 3

dds <- dds[keep, ]

cat("Genes retained:", nrow(dds), "\n")

# ------------------------------------------------------------
# 6. Run differential expression analysis
# ------------------------------------------------------------

cat("Running DESeq2...\n")

dds <- DESeq(dds)

cat("DESeq2 completed successfully.\n")

# ------------------------------------------------------------
# 7. Load gene annotations
# ------------------------------------------------------------

features <- fread(features_file, header = FALSE)

if (!all(feature_ids %in% features[[1]])) {
    stop("Some gene IDs could not be matched to features.tsv.")
}

gene_symbols <- setNames(
    as.character(features[[2]]),
    as.character(features[[1]])
)

# ------------------------------------------------------------
# 8. Volcano plot function
# ------------------------------------------------------------

make_volcano <- function(res, comparison) {

    df <- as.data.frame(res)

    df$feature_id <- rownames(df)

    df$gene_symbol <- unname(
        gene_symbols[df$feature_id]
    )

    df <- df[
        is.finite(df$log2FoldChange) &
        !is.na(df$padj),
        ,
        drop = FALSE
    ]

    if (nrow(df) == 0) {
        stop("No valid results for ", comparison)
    }

    df$neg_log10_padj <- -log10(
        pmax(df$padj, .Machine$double.xmin)
    )

    df$category <- "Not significant"

    df$category[
        df$padj < padj_cutoff &
        df$log2FoldChange >= lfc_cutoff
    ] <- "Upregulated"

    df$category[
        df$padj < padj_cutoff &
        df$log2FoldChange <= -lfc_cutoff
    ] <- "Downregulated"

    plot_colours <- c(
        "Not significant" = "grey75",
        "Upregulated" = "#D55E00",
        "Downregulated" = "#0072B2"
    )

    y_max <- max(df$neg_log10_padj)

    y_limit <- max(5, min(50, y_max * 1.1))

    # Plot
    draw_plot <- function() {

        par(mar = c(5, 5, 4, 2))

        plot(
            df$log2FoldChange,
            pmin(df$neg_log10_padj, y_limit),
            pch = 16,
            cex = 0.65,
            col = plot_colours[df$category],
            xlab = "Log2 fold change",
            ylab = expression(-log[10]("adjusted p-value")),
            main = paste("K562:", comparison),
            ylim = c(0, y_limit * 1.05),
            cex.lab = 1.2,
            cex.main = 1.3
        )

        grid(col = "grey85", lty = "dotted")

        abline(
            v = c(-lfc_cutoff, lfc_cutoff),
            h = -log10(padj_cutoff),
            lty = 2,
            col = "black"
        )

        # Highlight the 20 selected DE genes on all volcano plots

        panel_idx <- which(
            df$gene_symbol %in% heatmap_de_genes
        )

        if (length(panel_idx) > 0) {

            points(
                df$log2FoldChange[panel_idx],
                pmin(df$neg_log10_padj[panel_idx], y_limit),
                pch = 21,
                bg = unname(plot_colours[df$category[panel_idx]]),
                col = "black",
                lwd = 1.2,
                cex = 1.2
            )

            # Show gene names on the 8d vs 0h plot only
            if (comparison == "8d_vs_0h") {

                text(
                    df$log2FoldChange[panel_idx],
                    pmin(df$neg_log10_padj[panel_idx], y_limit),
                    labels = df$gene_symbol[panel_idx],
                    pos = 3,
                    font = 2,
                    cex = 0.65,
                    offset = 0.3
                )
            }
        }

        # Highlight ZBTB2 and PBX2 in yellow

        goi_idx <- which(
            df$gene_symbol %in% genes_of_interest
        )

        if (length(goi_idx) > 0) {

            points(
                df$log2FoldChange[goi_idx],
                pmin(df$neg_log10_padj[goi_idx], y_limit),
                pch = 21,
                bg = "#F0E442",
                col = "black",
                lwd = 1.3,
                cex = 1.6
            )

            text(
                df$log2FoldChange[goi_idx],
                pmin(df$neg_log10_padj[goi_idx], y_limit),
                labels = df$gene_symbol[goi_idx],
                pos = 3,
                font = 2,
                cex = 0.9
            )
        }

        legend(
            "topright",
            legend = c(
                names(plot_colours),
                "Top 20 heatmap DE genes",
                "ZBTB2 / PBX2"
            ),
            col = c(
                unname(plot_colours),
                "black",
                "black"
            ),
            pch = c(16, 16, 16, 21, 21),
            pt.bg = c(NA, NA, NA, "white", "#F0E442"),
            bty = "n",
            cex = 0.75
        )

        mtext(
            "FDR < 0.05 and |log2FC| > 1",
            side = 3,
            line = 0.2,
            cex = 0.8
        )
    }

    safe_name <- gsub("[^A-Za-z0-9]+", "_", comparison)

    png(
        file.path(output_dir, paste0("volcano_", safe_name, ".png")),
        width = 3000,
        height = 2400,
        res = 300
    )

    draw_plot()
    dev.off()

    pdf(
        file.path(output_dir, paste0("volcano_", safe_name, ".pdf")),
        width = 10,
        height = 8
    )

    draw_plot()
    dev.off()

    # Export complete result table, including NA-adjusted genes
    full_results <- as.data.frame(res)

    full_results$feature_id <- rownames(full_results)

    full_results$gene_symbol <- unname(
        gene_symbols[full_results$feature_id]
    )

    fwrite(
        as.data.table(full_results),
        file.path(output_dir, paste0("DESeq2_", safe_name, ".tsv")),
        sep = "\t"
    )

    significant <- sum(
        !is.na(full_results$padj) &
        full_results$padj < padj_cutoff &
        abs(full_results$log2FoldChange) >= lfc_cutoff
    )

    cat("Significant genes:", significant, "\n")

    cat(
        "Upregulated:",
        sum(df$category == "Upregulated"),
        "| Downregulated:",
        sum(df$category == "Downregulated"),
        "\n"
    )

    return(full_results)
}

# ------------------------------------------------------------
# 9. Perform all seven comparisons against 0h
# ------------------------------------------------------------

all_results <- list()

for (tp in timepoints[-1]) {

    comparison <- paste0(tp, "_vs_0h")

    cat("\n====================================\n")
    cat("Comparison:", comparison, "\n")
    cat("====================================\n")

    res <- results(
        dds,
        contrast = c("Timepoint", tp, "0h"),
        alpha = padj_cutoff
    )

    result_table <- make_volcano(
        res,
        comparison
    )

    all_results[[comparison]] <- result_table
}

# ------------------------------------------------------------
# 10. Extract ZBTB2 and PBX2 results
# ------------------------------------------------------------

goi_results <- rbindlist(
    lapply(names(all_results), function(comparison) {

        df <- as.data.table(all_results[[comparison]])

        selected <- df[
            gene_symbol %in% genes_of_interest
        ]

        selected[, Comparison := comparison]

        selected
    }),
    fill = TRUE
)

fwrite(
    goi_results,
    file.path(output_dir, "ZBTB2_PBX2_all_comparisons.tsv"),
    sep = "\t"
)

# ------------------------------------------------------------
# 11. Save analysis settings
# ------------------------------------------------------------

writeLines(
    c(
        paste("Design:", paste(deparse(design_formula), collapse = "")),
        paste("Matched replicate blocking:", use_replicate_block),
        "Reference: 0h",
        paste("Biological replicates per timepoint:",
              paste(unique(table(coldata$Timepoint)), collapse = ",")),
        paste("Adjusted p-value threshold:", padj_cutoff),
        paste("Absolute log2 fold-change threshold:", lfc_cutoff),
        paste("Genes of interest:", paste(genes_of_interest, collapse = ", "))
    ),
    file.path(output_dir, "analysis_settings.txt")
)

cat("\n====================================\n")
cat("ALL VOLCANO PLOTS COMPLETED\n")
cat("====================================\n")
cat("Output directory:", output_dir, "\n")

