library(data.table)

# Input files
pbx_file <- "/home/thomasjaspers/projects/chipseq/integrative_analysis/results/PBX2_promoter_gene_evidence.tsv"
zbt_file <- "/home/thomasjaspers/projects/chipseq/integrative_analysis/results/ZBTB33_promoter_gene_evidence.tsv"
rna_file <- "/home/thomasjaspers/projects/brbseq/results/volcano/DESeq2_4d_vs_0h.tsv"

# Read RNA-seq results
rna <- fread(rna_file)
rna[, gene_id_clean := sub("\\..*$", "", feature_id)]

# Read promoter evidence and standardise columns
read_evidence <- function(file, tf) {
  x <- fread(file)

  x[, gene_id_clean := sub("\\..*$", "", gene_id)]

  x <- x[, .(
    gene_id_clean,
    status = get(paste0(tf, "_promoter_status")),
    total_peaks = get(paste0("total_", tf, "_promoter_peaks")),
    unambiguous_peaks = unambiguous_peaks,
    ambiguous_peaks = ambiguous_peaks
  )]

  setnames(
    x,
    c("status", "total_peaks", "unambiguous_peaks", "ambiguous_peaks"),
    paste0(tf, "_", c("status", "total_peaks",
                      "unambiguous_peaks", "ambiguous_peaks"))
  )

  x
}

pbx <- read_evidence(pbx_file, "PBX2")
zbt <- read_evidence(zbt_file, "ZBTB33")

# Check for duplicate gene IDs before merging
stopifnot(!anyDuplicated(rna$gene_id_clean))
stopifnot(!anyDuplicated(pbx$gene_id_clean))
stopifnot(!anyDuplicated(zbt$gene_id_clean))

# Start with all genes tested in RNA-seq
result <- merge(rna, pbx, by = "gene_id_clean", all.x = TRUE)
result <- merge(result, zbt, by = "gene_id_clean", all.x = TRUE)

# Genes absent from promoter evidence have no identified promoter peaks
for (tf in c("PBX2", "ZBTB33")) {
  status_col <- paste0(tf, "_status")
  result[is.na(get(status_col)), (status_col) := "NO"]

  for (measure in c("total_peaks", "unambiguous_peaks", "ambiguous_peaks")) {
    col <- paste0(tf, "_", measure)
    result[is.na(get(col)), (col) := 0L]
  }
}

# Classify expression changes
result[, expression_status := fcase(
  is.na(padj), "Not tested",
  padj < 0.05 & log2FoldChange > 0, "Upregulated",
  padj < 0.05 & log2FoldChange < 0, "Downregulated",
  padj < 0.05, "Significant, no direction",
  default = "Not significant"
)]

# Define high-confidence promoter associations
result[, PBX2_associated := PBX2_status == "YES"]
result[, ZBTB33_associated := ZBTB33_status == "YES"]

# Create summary for each gene set
summarise_set <- function(label, selected, ambiguous) {
  x <- result[selected & !is.na(padj)]
  n <- nrow(x)

  tested <- !is.na(result$padj)
  significant <- result$padj < 0.05
  bound <- selected & tested

  a <- sum(bound & significant, na.rm = TRUE)
  b <- sum(bound & !significant, na.rm = TRUE)
  c <- sum(!bound & significant, na.rm = TRUE)
  d <- sum(!bound & !significant, na.rm = TRUE)

  ft <- fisher.test(matrix(c(a, b, c, d), nrow = 2, byrow = TRUE))

  data.table(
    TFOI = label,
    associated_genes = sum(selected),
    ambiguous_genes = sum(ambiguous),
    upregulated = sum(x$expression_status == "Upregulated"),
    downregulated = sum(x$expression_status == "Downregulated"),
    not_significant = sum(x$expression_status == "Not significant"),
    significant_total = sum(x$padj < 0.05),
    percent_significant = round(100 * sum(x$padj < 0.05) / n, 2),
    median_log2FC = median(x$log2FoldChange, na.rm = TRUE),
    enrichment_odds_ratio = unname(ft$estimate),
    enrichment_p_value = ft$p.value
  )
}

summary <- rbindlist(list(
  summarise_set("PBX2",
                result$PBX2_associated,
                result$PBX2_status == "AMBIG"),
  summarise_set("ZBTB33",
                result$ZBTB33_associated,
                result$ZBTB33_status == "AMBIG"),
  summarise_set("Both",
                result$PBX2_associated & result$ZBTB33_associated,
                result$PBX2_status == "AMBIG" |
                  result$ZBTB33_status == "AMBIG")
), fill = TRUE)

# Save detailed table and summary
setorder(result, padj)

fwrite(
  result,
  "PBX2_ZBTB33_RNA_expression_comparison.tsv",
  sep = "\t"
)

fwrite(
  summary,
  "PBX2_ZBTB33_RNA_expression_summary.tsv",
  sep = "\t"
)

cat("\nSUMMARY:\n")
print(summary)

cat("\nSaved files:\n")
cat("PBX2_ZBTB33_RNA_expression_comparison.tsv\n")
cat("PBX2_ZBTB33_RNA_expression_summary.tsv\n")
