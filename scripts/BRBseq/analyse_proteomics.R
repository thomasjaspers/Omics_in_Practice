library(data.table)

file <- "/scratch/Omics_in_practice/data/proteomics/Proper_filtered_DMSO_and_DMSO_drug_omics.txt"
p <- fread(file)

drug <- c("int_DMSO_drug_1", "int_DMSO_drug_2", "int_DMSO_drug_3")
control <- c("int_DMSO_1", "int_DMSO_2", "int_DMSO_3")
samples <- c(drug, control)

# Keep protein groups assigned to one gene only
p <- p[
    !is.na(Genes) & Genes != "" &
    !grepl("[;,|]", Genes)
]

# Log2-transform intensities; zero and missing values become NA
p[, (samples) := lapply(.SD, as.numeric), .SDcols = samples]

for (s in samples) {
    p[, (s) := fifelse(get(s) > 0, log2(get(s)), NA_real_)]
}

# Median-centre each sample to account for small loading differences
sample_medians <- sapply(samples, function(s) {
    median(p[[s]], na.rm = TRUE)
})

for (i in seq_along(samples)) {
    s <- samples[i]
    p[, (s) := get(s) - sample_medians[i]]
}

# Aggregate protein groups to one median intensity per gene per sample
gene <- p[, c(
    lapply(.SD, function(x) {
        if (all(is.na(x))) NA_real_ else median(x, na.rm = TRUE)
    }),
    list(
        protein_group_count = .N,
        protein_groups = paste(Protein.Group, collapse = ";")
    )
), by = "Genes", .SDcols = samples]

setnames(gene, "Genes", "gene_symbol")

# Calculate effect and Welch t-test for each gene
gene[, protein_log2FC := NA_real_]
gene[, protein_pvalue := NA_real_]
gene[, drug_n := 0L]
gene[, control_n := 0L]

for (i in seq_len(nrow(gene))) {
    d <- as.numeric(gene[i, ..drug])
    c <- as.numeric(gene[i, ..control])

    d <- d[!is.na(d)]
    c <- c[!is.na(c)]

    gene[i, drug_n := length(d)]
    gene[i, control_n := length(c)]

    if (length(d) > 0 && length(c) > 0) {
        gene[i, protein_log2FC := mean(d) - mean(c)]
    }

    if (length(d) >= 2 && length(c) >= 2) {
        gene[i, protein_pvalue := tryCatch(
            t.test(d, c)$p.value,
            error = function(e) NA_real_
        )]
    }
}

# Correct for multiple testing
gene[, protein_padj := p.adjust(protein_pvalue, method = "BH")]

# Classify protein evidence
gene[, protein_direction := fcase(
    is.na(protein_padj) | is.na(protein_log2FC), "NA",
    protein_padj < 0.05 & protein_log2FC > 0, "UP",
    protein_padj < 0.05 & protein_log2FC < 0, "DOWN",
    default = "NS"
)]

gene[, protein_significant := protein_direction %in% c("UP", "DOWN")]

gene[, protein_measured := drug_n > 0 & control_n > 0]

# Export results
result <- gene[, .(
    gene_symbol,
    protein_groups,
    protein_group_count,
    protein_log2FC,
    protein_pvalue,
    protein_padj,
    drug_n,
    control_n,
    protein_measured,
    protein_direction,
    protein_significant
)]

setorder(result, protein_padj)

fwrite(result, "results/protein_results.tsv", sep = "\t")

cat("\nProtein analysis completed\n")
cat("Genes:", nrow(result), "\n")
cat("UP:", sum(result$protein_direction == "UP"), "\n")
cat("DOWN:", sum(result$protein_direction == "DOWN"), "\n")
cat("NS:", sum(result$protein_direction == "NS"), "\n")
cat("NA:", sum(result$protein_direction == "NA"), "\n")
cat("Output: results/protein_results.tsv\n")
