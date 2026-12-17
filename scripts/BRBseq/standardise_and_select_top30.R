library(data.table)

# Load integrated table and protein source data
x <- fread("results/multiomics_evidence_table_final.tsv")

raw_protein <- fread(
  "/scratch/Omics_in_practice/data/proteomics/Proper_filtered_DMSO_and_DMSO_drug_omics.txt",
  select = "Genes"
)

# Identify genes involved in multi-gene protein assignments
ambiguous_rows <- raw_protein[
  !is.na(Genes) & grepl("[;,|]", Genes)
]

ambiguous_genes <- unique(trimws(unlist(
  strsplit(ambiguous_rows$Genes, "[;,|]")
)))

ambiguous_genes <- ambiguous_genes[
  !is.na(ambiguous_genes) & ambiguous_genes != ""
]

ambiguous_map <- data.table(
  gene_symbol = ambiguous_genes,
  protein_ambiguous_assignment = TRUE
)

# Add ambiguity flags to the integrated table
x <- merge(
  x, ambiguous_map,
  by = "gene_symbol",
  all.x = TRUE,
  sort = FALSE
)

x[is.na(protein_ambiguous_assignment),
  protein_ambiguous_assignment := FALSE]

# Standardise RNA direction
x[, RNA_direction := fcase(
  is.na(rna_tested) | !rna_tested, "NA",
  is.na(rna_significant), "NA",
  rna_significant & rna_log2FC > 0, "UP",
  rna_significant & rna_log2FC < 0, "DOWN",
  rna_tested & !rna_significant, "NS",
  default = "NA"
)]

# Standardise protein direction.
# Ambiguous-only assignments are AMBIG.
# Unique measurements with insufficient statistical evidence remain NA.
x[, Protein_direction := fcase(
  protein_direction %in% c("UP", "DOWN", "NS"), protein_direction,
  protein_ambiguous_assignment & !protein_measured, "AMBIG",
  default = "NA"
)]

# Current ChIP-seq and histone data are baseline signals,
# not differential measurements: no directional classification is possible.
x[, `:=`(
  TFOI_direction = "NA",
  Epi_direction = "NA"
)]

# Recalculate evidence patterns
rna_sig <- x$RNA_direction %in% c("UP", "DOWN")
protein_sig <- x$Protein_direction %in% c("UP", "DOWN")

same_direction <- rna_sig & protein_sig &
  x$RNA_direction == x$Protein_direction

opposite_direction <- rna_sig & protein_sig &
  x$RNA_direction != x$Protein_direction

x[, evidence_pattern := fcase(
  opposite_direction, "Discordant",
  same_direction, "RNA + protein",
  rna_sig & Protein_direction %in% c("NS", "NA"), "RNA only",
  protein_sig & RNA_direction %in% c("NS", "NA"), "Protein only",
  default = "Insufficient"
)]

# Descriptive evidence count:
# +1 significant RNA, +1 significant protein,
# +1 concordance, -1 discordance.
x[, evidence_count :=
  as.integer(rna_sig) +
  as.integer(protein_sig) +
  as.integer(same_direction) -
  as.integer(opposite_direction)
]

# Save the standardised full table
fwrite(
  x,
  "results/multiomics_evidence_table_standardised.tsv",
  sep = "\t",
  na = "NA"
)

# Select significant, concordant RNA-protein candidates.
# Protein evidence comes only from uniquely assigned protein groups.
candidates <- x[
  evidence_pattern == "RNA + protein" &
  RNA_direction %in% c("UP", "DOWN") &
  Protein_direction == RNA_direction &
  !is.na(rna_padj) &
  !is.na(protein_padj)
]

# Combined statistical evidence; effect sizes retained separately
candidates[, combined_significance :=
  -log10(pmax(rna_padj, 1e-300)) -
  log10(pmax(protein_padj, 1e-300))
]

candidates[, combined_effect :=
  abs(rna_log2FC) + abs(protein_log2FC)
]

setorder(candidates, -combined_significance, -combined_effect)

top30 <- candidates[1:min(30, .N), .(
  Rank = seq_len(min(30, .N)),
  Gene = gene_symbol,
  Ensembl_ID = gene_id,
  RNA_direction = RNA_direction,
  RNA_log2FC = round(rna_log2FC, 3),
  RNA_adj_p = signif(rna_padj, 3),
  Protein_direction = Protein_direction,
  Protein_log2FC = round(protein_log2FC, 3),
  Protein_adj_p = signif(protein_padj, 3),
  Protein_ambiguous_assignment = protein_ambiguous_assignment,
  PBX2_signal = round(PBX2_signal, 2),
  PBX2_peaks = PBX2_peak_count,
  ZBTB33_signal = round(ZBTB33_signal, 2),
  ZBTB33_peaks = ZBTB33_peak_count,
  H3K27ac = round(H3K27ac_signal, 2),
  H3K4me3 = round(H3K4me3_signal, 2),
  H3K27me3 = round(H3K27me3_signal, 2),
  Evidence_score = evidence_count,
  Combined_significance = round(combined_significance, 2)
)]

fwrite(
  top30,
  "results/top30_multiomics_candidates.tsv",
  sep = "\t",
  na = "NA"
)

cat("\nStandardised table:", nrow(x), "genes\n")
cat("Ambiguous protein-assignment genes:",
    sum(x$protein_ambiguous_assignment), "\n")
cat("\nEvidence patterns:\n")
print(x[, .N, by = evidence_pattern][order(-N)])
cat("\nConcordant candidates:", nrow(candidates), "\n")
cat("Top 30 output: results/top30_multiomics_candidates.tsv\n")
