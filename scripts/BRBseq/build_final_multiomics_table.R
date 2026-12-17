library(data.table)

# --------------------------------------------------
# 1. Load RNA-seq results: this defines the gene universe
# --------------------------------------------------

rna <- fread("results/volcano/DESeq2_4d_vs_0h.tsv")

rna[, gene_id := sub("\\.[0-9]+$", "", feature_id)]

setnames(rna,
         c("log2FoldChange", "padj"),
         c("rna_log2FC", "rna_padj"))

rna[, rna_direction := fcase(
    is.na(rna_padj) | is.na(rna_log2FC), "NA",
    rna_padj < 0.05 & rna_log2FC > 0, "UP",
    rna_padj < 0.05 & rna_log2FC < 0, "DOWN",
    default = "NS"
)]

rna[, rna_significant := rna_direction %in% c("UP", "DOWN")]
rna[, rna_tested := TRUE]

if (anyDuplicated(rna$gene_id)) {
    stop("Duplicate RNA gene IDs after removing version suffixes.")
}

# --------------------------------------------------
# 2. Load baseline expression and ChIP-seq scores
# --------------------------------------------------

base <- fread(
    "/home/thomasjaspers/projects/chipseq/integrative_analysis/results/Integrated_table.tsv"
)

base[, gene_id := sub("\\.[0-9]+$", "", GeneID)]

baseline <- base[, .(
    gene_id,
    baseline_mean_TPM = mean_TPM,
    baseline_logExpr = logExpr
)]

if (anyDuplicated(baseline$gene_id)) {
    stop("Duplicate IDs in baseline expression table.")
}

# Read the original score files (two columns, no headers)
read_score <- function(filename, new_name) {
    x <- fread(filename, header = FALSE)
    setnames(x, c("gene_id", new_name))
    x[, gene_id := sub("\\.[0-9]+$", "", gene_id)]
    x <- x[, .(score = median(get(new_name), na.rm = TRUE)), by = gene_id]
    setnames(x, "score", new_name)
    x
}

chip_dir <- "/home/thomasjaspers/projects/chipseq/integrative_analysis"

scores <- list(
    read_score(file.path(chip_dir, "scores/PBX2_scores.tsv"),
               "PBX2_signal"),
    read_score(file.path(chip_dir, "scores/ZBTB33_scores.tsv"),
               "ZBTB33_signal"),
    read_score(file.path(chip_dir, "scores/H3K27ac_scores.tsv"),
               "H3K27ac_signal"),
    read_score(file.path(chip_dir, "scores/H3K4me3_scores.tsv"),
               "H3K4me3_signal"),
    read_score(file.path(chip_dir, "scores/H3K27me3_scores.tsv"),
               "H3K27me3_signal")
)

# --------------------------------------------------
# 3. Add TFOI peak-overlap counts
# --------------------------------------------------

read_overlap <- function(filename, prefix) {
    x <- fread(filename, header = FALSE)

    # BED intersection: gene ID in column 4, peak coordinates in 8-10
    x[, gene_id := sub("\\.[0-9]+$", "", V4)]
    x[, peak_id := paste(V8, V9, V10, sep = ":")]

    out <- x[, .(peak_count = uniqueN(peak_id)), by = gene_id]
    setnames(out, "peak_count", paste0(prefix, "_peak_count"))
    out
}

overlaps <- list(
    read_overlap(file.path(chip_dir, "intersections/PBX2_overlap.tsv"),
                 "PBX2"),
    read_overlap(file.path(chip_dir, "intersections/ZBTB33_overlap.tsv"),
                 "ZBTB33")
)

# --------------------------------------------------
# 4. Load protein results
# --------------------------------------------------

protein <- fread("results/protein_results.tsv")

# Keep one row per gene symbol
if (anyDuplicated(protein$gene_symbol)) {
    stop("Duplicate gene symbols in protein results.")
}

setnames(protein, "gene_symbol", "protein_gene_symbol")

# --------------------------------------------------
# 5. Build the table using RNA-seq genes as universe
# --------------------------------------------------

result <- merge(rna, baseline, by = "gene_id", all.x = TRUE)

for (x in scores) {
    result <- merge(result, x, by = "gene_id", all.x = TRUE)
}

for (x in overlaps) {
    result <- merge(result, x, by = "gene_id", all.x = TRUE)
}

result <- merge(
    result,
    protein,
    by.x = "gene_symbol",
    by.y = "protein_gene_symbol",
    all.x = TRUE
)

if (nrow(result) != nrow(rna)) {
    stop("The merge changed the RNA gene universe. Check for duplicate mappings.")
}

# --------------------------------------------------
# 6. Coverage and evidence classifications
# --------------------------------------------------

score_cols <- c(
    "PBX2_signal", "ZBTB33_signal",
    "H3K27ac_signal", "H3K4me3_signal", "H3K27me3_signal"
)

for (s in score_cols) {
    result[is.na(get(s)), (s) := NA_real_]
}

result[, TFOI_measured :=
    !is.na(PBX2_signal) | !is.na(ZBTB33_signal)]

result[, epi_measured :=
    !is.na(H3K27ac_signal) |
    !is.na(H3K4me3_signal) |
    !is.na(H3K27me3_signal)]

result[, protein_measured := fifelse(
    is.na(protein_measured), FALSE, protein_measured
)]

result[, protein_direction := fifelse(
    is.na(protein_direction), "NA", protein_direction
)]

result[, protein_significant := protein_direction %in% c("UP", "DOWN")]

# Compare RNA and protein directions
result[, rna_protein_class := fcase(
    rna_direction %in% c("UP", "DOWN") &
        protein_direction == rna_direction, "Concordant",
    rna_direction %in% c("UP", "DOWN") &
        protein_direction %in% c("UP", "DOWN") &
        protein_direction != rna_direction, "Discordant",
    rna_direction %in% c("UP", "DOWN") &
        protein_direction == "NS", "RNA significant; protein NS",
    rna_direction %in% c("UP", "DOWN") &
        protein_direction == "NA", "RNA significant; protein unavailable",
    rna_direction == "NS" &
        protein_direction %in% c("UP", "DOWN"), "Protein significant; RNA NS",
    default = "Neither significant or insufficient"
)]

# Evidence patterns: only differential/significant evidence is counted.
# Baseline ChIP-seq signals are retained separately, not called significant.
result[, evidence_pattern := fcase(
    rna_direction %in% c("UP", "DOWN") &
        protein_direction %in% c("UP", "DOWN") &
        rna_direction != protein_direction, "Discordant",
    rna_direction %in% c("UP", "DOWN") &
        protein_direction %in% c("UP", "DOWN"), "RNA + protein",
    rna_direction %in% c("UP", "DOWN"), "RNA only",
    protein_direction %in% c("UP", "DOWN"), "Protein only",
    default = "Insufficient"
)]

# Descriptive evidence count
result[, evidence_count := 0L]

result[rna_direction %in% c("UP", "DOWN"),
       evidence_count := evidence_count + 1L]

result[protein_direction %in% c("UP", "DOWN"),
       evidence_count := evidence_count + 1L]

result[
    rna_direction %in% c("UP", "DOWN") &
    protein_direction %in% c("UP", "DOWN") &
    rna_direction == protein_direction,
    evidence_count := evidence_count + 1L
]

result[
    rna_direction %in% c("UP", "DOWN") &
    protein_direction %in% c("UP", "DOWN") &
    rna_direction != protein_direction,
    evidence_count := evidence_count - 1L
]

# Explicit caveats
result[, evidence_caveat := paste(
    "RNA: 4d vs 0h.",
    "Protein: DMSO-drug vs DMSO; comparability assumed, not confirmed.",
    "ChIP-seq: baseline binding/histone signals, not differential treatment evidence.",
    "Missing score means no score in the source file; not proof of no binding.",
    sep = " "
)]

# --------------------------------------------------
# 7. Arrange and export
# --------------------------------------------------

wanted <- c(
    "gene_id", "gene_symbol",
    "rna_log2FC", "rna_padj", "rna_significant",
    "rna_direction", "rna_tested",
    "PBX2_signal", "PBX2_peak_count",
    "ZBTB33_signal", "ZBTB33_peak_count",
    "H3K27ac_signal", "H3K4me3_signal", "H3K27me3_signal",
    "TFOI_measured", "epi_measured",
    "protein_groups", "protein_group_count",
    "protein_log2FC", "protein_pvalue", "protein_padj",
    "protein_measured", "protein_direction", "protein_significant",
    "rna_protein_class", "evidence_pattern",
    "evidence_count", "evidence_caveat",
    "baseline_mean_TPM", "baseline_logExpr"
)

setcolorder(result, c(wanted, setdiff(names(result), wanted)))

fwrite(result, "results/multiomics_evidence_table_final.tsv", sep = "\t")

cat("\nFINAL MULTI-OMICS TABLE CREATED\n")
cat("Genes:", nrow(result), "\n")
cat("TFOI measured:", sum(result$TFOI_measured), "\n")
cat("Epigenome scores available:", sum(result$epi_measured), "\n")
cat("Protein measured:", sum(result$protein_measured), "\n")
cat("RNA significant:", sum(result$rna_significant), "\n")
cat("Protein significant:", sum(result$protein_significant), "\n")
cat("\nEvidence patterns:\n")
print(result[, .N, by = evidence_pattern][order(-N)])
cat("\nOutput: results/multiomics_evidence_table_final.tsv\n")
