
# ============================================================
# Integrative analysis of ChIP-seq and RNA-seq in K562 cells
# TFOI: ZBTB33 and PBX2
# ============================================================

suppressPackageStartupMessages({
    library(dplyr)
    library(ggplot2)
})

O <- path.expand("~/projects/chipseq/integrative_analysis")
D <- "/scratch/Omics_in_practice/data"

scores_dir <- file.path(O, "scores")
output_dir <- file.path(O, "results")

dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)

# ------------------------------------------------------------
# 1. Load RNA-seq expression data
# ------------------------------------------------------------

expr <- read.delim(
    file.path(D, "RNAseq_polyA_K562/GRCh38-TPM.tsv"),
    check.names=FALSE
)

# Identify biological replicate columns
sample_cols <- grep(
    "^K562RNAseqrep",
    names(expr),
    value=TRUE
)

if(length(sample_cols) != 3) {
    stop("Expected three RNA-seq biological replicates.")
}

# Remove Ensembl version suffixes
expr$GeneID <- sub("\\.[0-9]+$", "", expr$gene)

# Calculate mean expression across replicates
expression <- data.frame(
    GeneID=expr$GeneID,
    mean_TPM=rowMeans(expr[, sample_cols, drop=FALSE], na.rm=TRUE)
)

expression <- expression[!duplicated(expression$GeneID), ]

expression$logExpr <- log2(expression$mean_TPM + 1)

cat("RNA-seq genes:", nrow(expression), "\n")

# ------------------------------------------------------------
# 2. Load gene annotation / gene symbols
# ------------------------------------------------------------

tss <- read.delim(
    file.path(O, "promoters/TSS.bed"),
    header=FALSE,
    sep="\t",
    col.names=c(
        "chr", "start", "end",
        "GeneID", "gene_symbol", "strand"
    )
)

gene_map <- unique(tss[, c("GeneID", "gene_symbol")])

gene_map <- gene_map[!duplicated(gene_map$GeneID), ]

# ------------------------------------------------------------
# 3. Combine RNA-seq and gene annotation
# ------------------------------------------------------------

data <- expression %>%
    left_join(gene_map, by="GeneID")

cat("Genes matched to GENCODE:",
    sum(!is.na(data$gene_symbol)), "\n")

# ------------------------------------------------------------
# 4. Import ChIP-seq peak scores
# ------------------------------------------------------------

marks <- c(
    "ZBTB33",
    "PBX2",
    "H3K27ac",
    "H3K4me3",
    "H3K27me3"
)

for(mark in marks) {

    file <- file.path(
        scores_dir,
        paste0(mark, "_scores.tsv")
    )

    scores <- read.delim(
        file,
        header=FALSE,
        sep="\t",
        col.names=c("GeneID", mark)
    )

    scores$GeneID <- sub("\\.[0-9]+$", "", scores$GeneID)

    scores[[mark]] <- as.numeric(scores[[mark]])

    scores <- scores[!duplicated(scores$GeneID), ]

    data <- left_join(data, scores, by="GeneID")

    # No overlapping peak = zero promoter peak signal
    data[[mark]][is.na(data[[mark]])] <- 0
}

# ------------------------------------------------------------
# 5. Export integrated table
# ------------------------------------------------------------

data <- data %>%
    select(
        GeneID,
        gene_symbol,
        mean_TPM,
        logExpr,
        all_of(marks)
    )

write.table(
    data,
    file.path(output_dir, "Integrated_table.tsv"),
    sep="\t",
    quote=FALSE,
    row.names=FALSE
)

cat("Integrated table:", nrow(data), "genes\n")

# ------------------------------------------------------------
# 6. Spearman correlations
# ------------------------------------------------------------

cor_vars <- c(marks, "logExpr")

cor_matrix <- cor(
    data[, cor_vars],
    method="spearman",
    use="complete.obs"
)

write.table(
    cor_matrix,
    file.path(output_dir, "Correlation_matrix.tsv"),
    sep="\t",
    quote=FALSE
)

# Calculate individual correlation tests
pairs <- combn(cor_vars, 2, simplify=FALSE)

cor_results <- lapply(pairs, function(pair) {

    test <- cor.test(
        data[[pair[1]]],
        data[[pair[2]]],
        method="spearman",
        exact=FALSE
    )

    data.frame(
        Variable1=pair[1],
        Variable2=pair[2],
        Spearman_rho=unname(test$estimate),
        p_value=test$p.value
    )
})

cor_results <- do.call(rbind, cor_results)

cor_results$adjusted_p <- p.adjust(
    cor_results$p_value,
    method="BH"
)

write.table(
    cor_results,
    file.path(output_dir, "Correlation_results.tsv"),
    sep="\t",
    quote=FALSE,
    row.names=FALSE
)

# ------------------------------------------------------------
# 7. Correlation heatmap

heatmap_data <- as.data.frame(as.table(cor_matrix))

p_heatmap <- ggplot(
    heatmap_data,
    aes(x=Var1, y=Var2, fill=Freq)
) +
    geom_tile(color="white") +
    geom_text(aes(label=sprintf("%.2f", Freq)), size=4) +
    scale_fill_gradient2(
        low="blue",
        mid="white",
        high="red",
        midpoint=0,
        limits=c(-1, 1)
    ) +
    coord_fixed() +
    theme_bw() +
    theme(
        axis.text.x=element_text(angle=45, hjust=1),
        axis.title=element_blank()
    ) +
    labs(fill="Spearman rho", title="Correlation heatmap")

ggsave(
    file.path(output_dir, "Correlation_heatmap.png"),
    plot=p_heatmap,
    width=8,
    height=7,
    dpi=300
)

# 8. Scatterplots: ChIP-seq signal versus expression
# ------------------------------------------------------------

plot_data <- data

# Log-transform peak signals for more readable plots
for(mark in marks) {
    plot_data[[mark]] <- log2(plot_data[[mark]] + 1)
}

for(mark in marks) {

    p <- ggplot(
        plot_data,
        aes(x=.data[[mark]], y=logExpr)
    ) +
        geom_point(alpha=0.25, size=1) +
        geom_smooth(method="lm", se=TRUE) +
        theme_bw() +
        labs(
            title=paste(mark, "versus gene expression"),
            x=paste0("log2(", mark, " peak signal + 1)"),
            y="log2(mean TPM + 1)"
        )

    ggsave(
        file.path(
            output_dir,
            paste0(mark, "_vs_expression.png")
        ),
        plot=p,
        width=7,
        height=5,
        dpi=300
    )
}

# ------------------------------------------------------------
# 9. Multiple linear regression
# ------------------------------------------------------------

# Log-transform predictors to reduce skewness
for(mark in marks) {
    data[[paste0(mark, "_log2")]] <- log2(data[[mark]] + 1)
}

predictors <- paste0(marks, "_log2")

model_formula <- as.formula(
    paste(
        "logExpr ~",
        paste(predictors, collapse=" + ")
    )
)

model <- lm(model_formula, data=data)

capture.output(
    summary(model),
    file=file.path(output_dir, "Regression_results.txt")
)

# ------------------------------------------------------------
# 10. Report
# ------------------------------------------------------------

cat("\n========== CORRELATION RESULTS ==========\n")
print(cor_results)

cat("\n========== REGRESSION RESULTS ==========\n")
print(summary(model))

cat("\n========== OUTPUT FILES ==========\n")
print(list.files(output_dir))

