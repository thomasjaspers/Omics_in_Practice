library(data.table)

# Read the integrated evidence table
dt <- fread("results/multiomics_evidence_table.tsv")

# Select significant genes with at least twofold change
candidates <- dt[
    !is.na(rna_padj) &
    rna_padj < 0.05 &
    abs(rna_log2FC) >= 1
]

# Rank by adjusted p-value, then absolute fold change
setorder(candidates, rna_padj)
candidates[, abs_log2FC := abs(rna_log2FC)]
setorder(candidates, rna_padj, -abs_log2FC)

# Select the top 30
candidates <- candidates[1:30]
candidates[, candidate_rank := .I]

# Put rank and key information first
setcolorder(candidates, c(
    "candidate_rank",
    "feature_id",
    "gene_symbol",
    "rna_direction",
    "rna_log2FC",
    "rna_padj",
    "baseline_mean_TPM",
    "baseline_ZBTB33_signal",
    "baseline_PBX2_signal",
    "baseline_H3K27ac_signal",
    "baseline_H3K4me3_signal",
    "baseline_H3K27me3_signal",
    "evidence_pattern",
    "protein_status"
))

# Export
fwrite(candidates, "results/top30_candidates.tsv", sep = "\t")

# Summary
cat("Candidates selected:", nrow(candidates), "\n")
cat("UP:", sum(candidates$rna_direction == "UP"), "\n")
cat("DOWN:", sum(candidates$rna_direction == "DOWN"), "\n")
cat("Output: results/top30_candidates.tsv\n")
