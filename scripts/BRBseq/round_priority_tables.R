files <- c(
  "results/multiomics_evidence_table_clean.tsv",
  "results/top30_multiomics_candidates.tsv"
)

for (file in files) {
  x <- read.delim(file, check.names = FALSE, stringsAsFactors = FALSE)

  for (col in names(x)) {
    if (is.numeric(x[[col]])) {

      # Keep ranks, counts and evidence scores as integers
      if (col %in% c(
        "Priority_rank", "Rank", "Evidence_score",
        "PBX2_promoter_peak_count",
        "PBX2_unambiguous_promoter_peaks",
        "PBX2_ambiguous_promoter_peaks",
        "PBX2_peak_count", "ZBTB33_peak_count"
      )) {
        x[[col]] <- round(x[[col]], 0)

      # Preserve small adjusted p-values using 3 significant figures
      } else if (grepl("padj|p_value|pvalue|adj_p", col, ignore.case = TRUE)) {
        x[[col]] <- ifelse(
          is.na(x[[col]]),
          NA,
          format(x[[col]], scientific = TRUE, digits = 3, trim = TRUE)
        )

      # Round other numeric values to 3 decimal places
      } else {
        x[[col]] <- round(x[[col]], 3)
      }
    }
  }

  write.table(
    x, file,
    sep = "\t", quote = TRUE,
    row.names = FALSE, na = "NA"
  )

  cat("Updated:", file, "\n")
}
