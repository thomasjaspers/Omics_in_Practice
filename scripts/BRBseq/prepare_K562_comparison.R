library(data.table)

# Read the count matrix: its first row contains the column names
x <- fread("umi_counts_samples.txt", header = FALSE)

header <- as.character(unlist(x[1, ]))
setnames(x, header)
x <- x[-1]

# Extract gene symbols
x[, gene_symbol := sub(
  "_ENSG[0-9]+(\\.[0-9]+)?$", "", gene
)]

# Remove empty identifiers
x <- x[!is.na(gene_symbol) & gene_symbol != ""]

# Convert counts to a numeric matrix
sample_cols <- as.character(1:24)
counts <- as.matrix(x[, ..sample_cols])
storage.mode(counts) <- "numeric"

rownames(counts) <- x$gene_symbol

# Combine duplicate gene symbols by summing counts
counts <- rowsum(counts, group = rownames(counts))

# Normalise each sample to 10,000 counts and log-transform
library_sizes <- colSums(counts)

normalised <- sweep(counts, 2, library_sizes, "/") * 10000
log_normalised <- log1p(normalised)

# Read and validate metadata
metadata <- fread("sample_metadata.tsv")
metadata[, Sample := as.character(Sample)]

stopifnot(setequal(metadata$Sample, sample_cols))

# Average the three replicates for each timepoint
timepoints <- c("0h", "6h", "1d", "2d", "3d", "4d", "7d", "8d")

timepoint_means <- sapply(timepoints, function(tp) {
  samples <- metadata[Timepoint == tp, Sample]
  rowMeans(log_normalised[, samples, drop = FALSE])
})

colnames(timepoint_means) <- paste0("K562_", timepoints)

# Save timepoint expression matrix
output <- data.table(
  Gene = rownames(timepoint_means),
  timepoint_means,
  check.names = FALSE
)

fwrite(
  output,
  "results/K562_log1p_normalised_timepoint_means.tsv",
  sep = "\t"
)

# Also save individual sample expression values
sample_output <- data.table(
  Gene = rownames(log_normalised),
  log_normalised,
  check.names = FALSE
)

fwrite(
  sample_output,
  "results/K562_log1p_normalised_samples.tsv",
  sep = "\t"
)

cat("\nK562 preparation completed.\n")
cat("Original genes:", nrow(x), "\n")
cat("Unique gene symbols:", nrow(counts), "\n")
cat("Samples:", ncol(counts), "\n")
cat("\nLibrary sizes:\n")
print(library_sizes)

cat("\nTimepoints:\n")
print(metadata[, .(samples = .N), by = Timepoint])

cat("\nSaved:\n")
cat("results/K562_log1p_normalised_timepoint_means.tsv\n")
cat("results/K562_log1p_normalised_samples.tsv\n")
