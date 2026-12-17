library(data.table)

x <- fread("results/multiomics_evidence_table_final.tsv")

# Select and rename the columns needed for interpretation
clean <- x[, .(
  Gene = gene_symbol,
  Ensembl_ID = gene_id,

  RNA_log2FC = rna_log2FC,
  RNA_adj_p = rna_padj,
  RNA_status = rna_direction,

  PBX2_signal = PBX2_signal,
  PBX2_peaks = PBX2_peak_count,
  ZBTB33_signal = ZBTB33_signal,
  ZBTB33_peaks = ZBTB33_peak_count,

  H3K27ac = H3K27ac_signal,
  H3K4me3 = H3K4me3_signal,
  H3K27me3 = H3K27me3_signal,

  Protein_log2FC = protein_log2FC,
  Protein_adj_p = protein_padj,
  Protein_status = protein_direction,

  Evidence_pattern = evidence_pattern,
  Evidence_score = evidence_count
)]

# Round numerical values for readability
numeric_cols <- c(
  "RNA_log2FC", "RNA_adj_p",
  "PBX2_signal", "ZBTB33_signal",
  "H3K27ac", "H3K4me3", "H3K27me3",
  "Protein_log2FC", "Protein_adj_p"
)

clean[, (numeric_cols) := lapply(.SD, \(v) round(v, 3)),
      .SDcols = numeric_cols]

# Make missing values explicit
clean[, (names(clean)) := lapply(.SD, \(v) {
  if (is.numeric(v)) v[is.na(v)] <- NA_real_
  v
})]

# Sort: strongest evidence first, then RNA significance
setorder(clean, -Evidence_score, RNA_adj_p, na.last = TRUE)

fwrite(
  clean,
  "results/multiomics_evidence_table_clean.tsv",
  sep = "\t",
  na = "NA"
)

cat("Clean table created:", nrow(clean), "genes\n")
