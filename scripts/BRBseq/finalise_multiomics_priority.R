base_dir <- "/home/thomasjaspers/projects/brbseq"
chip_dir <- "/home/thomasjaspers/projects/chipseq/integrative_analysis"

input_file <- file.path(base_dir, "results/multiomics_evidence_table_standardised.tsv")
zbtb_file <- file.path(chip_dir, "results/ZBTB33_promoter_gene_evidence.tsv")

x <- read.delim(input_file, check.names = FALSE, stringsAsFactors = FALSE)
z <- read.delim(zbtb_file, check.names = FALSE, stringsAsFactors = FALSE)

# Prepare ZBTB33 promoter evidence
z <- z[, c("gene_id", "total_ZBTB33_promoter_peaks",
           "unambiguous_peaks", "ambiguous_peaks",
           "ZBTB33_promoter_status")]

names(z) <- c("gene_id", "ZBTB33_promoter_peak_count",
              "ZBTB33_unambiguous_promoter_peaks",
              "ZBTB33_ambiguous_promoter_peaks",
              "ZBTB33_promoter_status")

# Remove any previous ZBTB33 columns before merging
x <- x[, !names(x) %in% setdiff(names(z), "gene_id"), drop = FALSE]

# Preserve original gene order
x$.original_order <- seq_len(nrow(x))
x <- merge(x, z, by = "gene_id", all.x = TRUE, sort = FALSE)
x <- x[order(x$.original_order), ]
x$.original_order <- NULL

# Genes without a promoter overlap
x$ZBTB33_promoter_status[is.na(x$ZBTB33_promoter_status)] <- "NO"

count_cols <- c("ZBTB33_promoter_peak_count",
                "ZBTB33_unambiguous_promoter_peaks",
                "ZBTB33_ambiguous_promoter_peaks")

for (col in count_cols) {
  x[[col]][is.na(x[[col]])] <- 0
}

# Convert significance columns to logical
as_bool <- function(v) {
  if (is.logical(v)) return(v)
  tolower(as.character(v)) %in% c("true", "t", "1")
}

rna_sig <- as_bool(x$rna_significant)
protein_sig <- as_bool(x$protein_significant)

rna_dir <- as.character(x$RNA_direction)
protein_dir <- as.character(x$Protein_direction)

# Evidence components
x$ZBTB33_promoter_support <- x$ZBTB33_promoter_status == "YES"
x$RNA_support <- rna_sig
x$Protein_support <- protein_sig

x$RNA_protein_concordant <- (
  rna_sig & protein_sig &
  rna_dir %in% c("UP", "DOWN") &
  protein_dir %in% c("UP", "DOWN") &
  rna_dir == protein_dir
)

x$RNA_protein_discordant <- (
  rna_sig & protein_sig &
  rna_dir %in% c("UP", "DOWN") &
  protein_dir %in% c("UP", "DOWN") &
  rna_dir != protein_dir
)

# Final score: ZBTB33, RNA, protein, concordance, discordance
x$Evidence_score <-
  as.integer(x$ZBTB33_promoter_support) +
  as.integer(rna_sig) +
  as.integer(protein_sig) +
  as.integer(x$RNA_protein_concordant) -
  as.integer(x$RNA_protein_discordant)

# Evidence pattern
x$evidence_pattern <- vapply(seq_len(nrow(x)), function(i) {
  parts <- character(0)

  if (x$ZBTB33_promoter_status[i] == "YES") {
    parts <- c(parts, "ZBTB33 promoter")
  } else if (x$ZBTB33_promoter_status[i] == "AMBIG") {
    parts <- c(parts, "ambiguous ZBTB33")
  }

  if (rna_sig[i]) parts <- c(parts, "RNA")
  if (protein_sig[i]) parts <- c(parts, "protein")

  if (x$RNA_protein_concordant[i]) {
    parts <- c(parts, "RNA-protein concordant")
  } else if (x$RNA_protein_discordant[i]) {
    parts <- c(parts, "RNA-protein discordant")
  }

  if (length(parts) == 0) "No significant evidence"
  else paste(parts, collapse = " + ")
}, character(1))

# Combined significance for ranking within each score
rna_p <- suppressWarnings(as.numeric(x$rna_padj))
protein_p <- suppressWarnings(as.numeric(x$protein_padj))

rna_strength <- ifelse(rna_sig & !is.na(rna_p),
                       -log10(pmax(rna_p, 1e-300)), 0)
protein_strength <- ifelse(protein_sig & !is.na(protein_p),
                           -log10(pmax(protein_p, 1e-300)), 0)

x$Combined_significance <- rna_strength + protein_strength

# Rank by score, then combined significance, then RNA effect size
x <- x[order(-x$Evidence_score,
             -x$Combined_significance,
             -abs(x$rna_log2FC),
             na.last = TRUE), ]

x$Priority_rank <- seq_len(nrow(x))

# Save the full-precision standardised table
write.table(
  x,
  file.path(base_dir, "results/multiomics_evidence_table_standardised.tsv"),
  sep = "\t", quote = TRUE, row.names = FALSE, na = "NA"
)

# Helper: round numerical values for readable output
round_readable <- function(df) {
  for (col in names(df)) {
    if (is.numeric(df[[col]])) {
      if (grepl("padj|pvalue|p_value", col, ignore.case = TRUE)) {
        df[[col]] <- ifelse(
          is.na(df[[col]]), NA,
          format(df[[col]], scientific = TRUE, digits = 3, trim = TRUE)
        )
      } else if (grepl("rank|count|peaks|score", col, ignore.case = TRUE)) {
        df[[col]] <- round(df[[col]], 0)
      } else {
        df[[col]] <- round(df[[col]], 3)
      }
    }
  }
  df
}

# Clean full table
clean_cols <- c(
  "Priority_rank", "gene_symbol", "gene_id", "Evidence_score",
  "evidence_pattern",
  "ZBTB33_promoter_status", "ZBTB33_promoter_peak_count",
  "ZBTB33_unambiguous_promoter_peaks",
  "ZBTB33_ambiguous_promoter_peaks",
  "RNA_direction", "rna_log2FC", "rna_padj",
  "Protein_direction", "protein_log2FC", "protein_padj",
  "RNA_protein_concordant", "RNA_protein_discordant",
  "PBX2_promoter_status", "PBX2_promoter_peak_count",
  "PBX2_signal", "PBX2_peak_count",
  "ZBTB33_signal", "ZBTB33_peak_count",
  "H3K27ac_signal", "H3K4me3_signal", "H3K27me3_signal"
)

clean_cols <- clean_cols[clean_cols %in% names(x)]
clean <- x[, clean_cols, drop = FALSE]

names(clean)[names(clean) == "gene_symbol"] <- "Gene"
names(clean)[names(clean) == "gene_id"] <- "Ensembl_ID"

clean <- round_readable(clean)

write.table(
  clean,
  file.path(base_dir, "results/multiomics_evidence_table_clean.tsv"),
  sep = "\t", quote = TRUE, row.names = FALSE, na = "NA"
)

# Top 30 positive-score candidates
eligible <- x[x$Evidence_score > 0, , drop = FALSE]
top30 <- head(eligible, 30)

top_cols <- c(
  "Priority_rank", "gene_symbol", "gene_id", "Evidence_score",
  "evidence_pattern", "ZBTB33_promoter_status",
  "ZBTB33_promoter_peak_count",
  "ZBTB33_unambiguous_promoter_peaks",
  "RNA_direction", "rna_log2FC", "rna_padj",
  "Protein_direction", "protein_log2FC", "protein_padj",
  "PBX2_promoter_status", "PBX2_signal",
  "ZBTB33_signal", "H3K27ac_signal",
  "H3K4me3_signal", "H3K27me3_signal",
  "Combined_significance"
)

top_cols <- top_cols[top_cols %in% names(top30)]
top30 <- top30[, top_cols, drop = FALSE]

names(top30)[names(top30) == "gene_symbol"] <- "Gene"
names(top30)[names(top30) == "gene_id"] <- "Ensembl_ID"

top30 <- round_readable(top30)

write.table(
  top30,
  file.path(base_dir, "results/top30_multiomics_candidates.tsv"),
  sep = "\t", quote = TRUE, row.names = FALSE, na = "NA"
)

# Summary
cat("\nFinal ZBTB33-based priority table generated\n")
cat("Total genes:", nrow(x), "\n")
cat("ZBTB33 promoter YES:", sum(x$ZBTB33_promoter_status == "YES"), "\n")
cat("ZBTB33 promoter AMBIG:", sum(x$ZBTB33_promoter_status == "AMBIG"), "\n")
cat("ZBTB33 promoter NO:", sum(x$ZBTB33_promoter_status == "NO"), "\n")
cat("RNA significant:", sum(rna_sig), "\n")
cat("Protein significant:", sum(protein_sig), "\n")
cat("RNA-protein concordant:", sum(x$RNA_protein_concordant), "\n")
cat("RNA-protein discordant:", sum(x$RNA_protein_discordant), "\n")
cat("Genes with positive score:", sum(x$Evidence_score > 0), "\n")

cat("\nEvidence score distribution:\n")
print(table(x$Evidence_score))

cat("\nTop 30:\n")
print(top30[, c("Priority_rank", "Gene", "Evidence_score",
                "ZBTB33_promoter_status", "RNA_direction",
                "Protein_direction")])
