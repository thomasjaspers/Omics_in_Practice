library(data.table)

rna <- fread("results/volcano/DESeq2_4d_vs_0h.tsv")
epi <- fread("/home/thomasjaspers/projects/chipseq/integrative_analysis/results/Integrated_table.tsv")

# Match Ensembl IDs by removing version suffixes
rna[, gene_id_clean := sub("\\.[0-9]+$", "", feature_id)]
epi[, gene_id_clean := sub("\\.[0-9]+$", "", GeneID)]

if (anyDuplicated(rna$gene_id_clean)) {
    stop("Duplicate RNA gene IDs after removing version suffixes.")
}
if (anyDuplicated(epi$gene_id_clean)) {
    stop("Duplicate integrated-table gene IDs after removing version suffixes.")
}

# Select baseline context columns
epi_small <- epi[, .(
    gene_id_clean,
    baseline_mean_TPM = mean_TPM,
    baseline_logExpr = logExpr,
    baseline_ZBTB33_signal = ZBTB33,
    baseline_PBX2_signal = PBX2,
    baseline_H3K27ac_signal = H3K27ac,
    baseline_H3K4me3_signal = H3K4me3,
    baseline_H3K27me3_signal = H3K27me3
)]

# Keep all RNA-seq genes
result <- merge(rna, epi_small, by = "gene_id_clean", all.x = TRUE)

# Rename RNA columns
setnames(result,
         c("log2FoldChange", "padj"),
         c("rna_log2FC", "rna_padj"))

result[, rna_tested := TRUE]

# Classify RNA evidence
result[, rna_direction := fcase(
    is.na(rna_padj) | is.na(rna_log2FC), "NA",
    rna_padj < 0.05 & rna_log2FC > 0, "UP",
    rna_padj < 0.05 & rna_log2FC < 0, "DOWN",
    default = "NS"
)]

# Evidence classification: only RNA currently represents treatment-associated evidence
result[, evidence_pattern := "Insufficient"]
result[rna_direction %in% c("UP", "DOWN"),
       evidence_pattern := "RNA only"]

result[, evidence_count_current := fifelse(
    rna_direction %in% c("UP", "DOWN"), 1L,
    fifelse(rna_direction == "NA", NA_integer_, 0L)
)]

# Protein data not yet integrated
result[, protein_direction := "NA"]
result[, protein_status := "Not integrated"]

# Baseline table matching
result[, baseline_table_matched := !is.na(baseline_mean_TPM)]

# Caveat
result[, evidence_caveat :=
    "RNA: 4d vs 0h. ChIP-seq scores are baseline context, not differential evidence. Previous integrated table replaced missing promoter scores with zero; zero does not prove absence of binding. Protein data not integrated."]

# Remove temporary ID column
result[, gene_id_clean := NULL]

# Arrange columns
setcolorder(result, c(
    "feature_id", "gene_symbol",
    "rna_log2FC", "rna_padj", "rna_direction", "rna_tested",
    "baseline_mean_TPM", "baseline_logExpr",
    "baseline_ZBTB33_signal", "baseline_PBX2_signal",
    "baseline_H3K27ac_signal", "baseline_H3K4me3_signal",
    "baseline_H3K27me3_signal", "baseline_table_matched",
    "protein_direction", "protein_status",
    "evidence_pattern", "evidence_count_current", "evidence_caveat"
))

# Export
fwrite(result, "results/multiomics_evidence_table.tsv", sep = "\t")

# Summary
cat("\nTable created successfully.\n")
cat("Total genes:", nrow(result), "\n")
cat("Matched to baseline table:", sum(result$baseline_table_matched), "\n")
cat("Not matched:", sum(!result$baseline_table_matched), "\n")
cat("RNA UP:", sum(result$rna_direction == "UP"), "\n")
cat("RNA DOWN:", sum(result$rna_direction == "DOWN"), "\n")
cat("RNA NS:", sum(result$rna_direction == "NS"), "\n")
cat("RNA NA:", sum(result$rna_direction == "NA"), "\n")
cat("Output: results/multiomics_evidence_table.tsv\n")
