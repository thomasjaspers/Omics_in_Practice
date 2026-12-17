library(data.table)

candidates <- fread("top30_multiomics_candidates.tsv")

# Remove any Ensembl version suffix, if present
candidates[, Ensembl_ID_clean := sub("\\..*$", "", Ensembl_ID)]

read_peak_overlaps <- function(file, mark) {
  x <- fread(file, header = FALSE)

  # Column 4 = gene ID; column 11 = peak identifier
  x <- x[, .(
    Gene_ID = sub("\\..*$", "", as.character(V4)),
    Peak_ID = as.character(V11)
  )]

  # Count unique peaks per gene
  x <- unique(x)[, .(Peak_count = uniqueN(Peak_ID)), by = Gene_ID]

  setnames(x, "Peak_count", paste0(mark, "_peaks"))
  x
}

h27ac <- read_peak_overlaps(
  "/home/thomasjaspers/projects/chipseq/integrative_analysis/intersections/H3K27ac_overlap.tsv",
  "H3K27ac"
)

h4me3 <- read_peak_overlaps(
  "/home/thomasjaspers/projects/chipseq/integrative_analysis/intersections/H3K4me3_overlap.tsv",
  "H3K4me3"
)

h27me3 <- read_peak_overlaps(
  "/home/thomasjaspers/projects/chipseq/integrative_analysis/intersections/H3K27me3_overlap.tsv",
  "H3K27me3"
)

result <- copy(candidates)

result <- merge(
  result, h27ac,
  by.x = "Ensembl_ID_clean", by.y = "Gene_ID",
  all.x = TRUE
)

result <- merge(
  result, h4me3,
  by.x = "Ensembl_ID_clean", by.y = "Gene_ID",
  all.x = TRUE
)

result <- merge(
  result, h27me3,
  by.x = "Ensembl_ID_clean", by.y = "Gene_ID",
  all.x = TRUE
)

count_columns <- c("H3K27ac_peaks", "H3K4me3_peaks", "H3K27me3_peaks")

for (col in count_columns) {
  set(result, which(is.na(result[[col]])), col, 0L)
}

result[, Active_mark_peaks := H3K27ac_peaks + H3K4me3_peaks]

result[, Epigenomic_support := as.integer(
  H3K27ac_peaks + H3K4me3_peaks + H3K27me3_peaks > 0
)]

setorder(result, Priority_rank)

output <- result[, .(
  Priority_rank,
  Gene,
  Ensembl_ID,
  H3K27ac_peaks,
  H3K4me3_peaks,
  H3K27me3_peaks,
  Active_mark_peaks,
  Epigenomic_support
)]

fwrite(output, "histone_support_top30.tsv", sep = "\t")

cat("Histone support table created.\n")
cat("Output: histone_support_top30.tsv\n\n")
print(output)
