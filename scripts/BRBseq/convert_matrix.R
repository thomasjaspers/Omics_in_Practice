library(Matrix)
library(data.table)

# Input and output paths
matrix_dir <- "results/starsolo/Solo.out/Gene/raw"
matrix_file <- "umiDedup-1MM_Directional.mtx"
output_file <- "results/umi_counts.txt"

# Read sparse count matrix
mat_sparse <- readMM(file.path(matrix_dir, matrix_file))

# Read gene identifiers and sample barcodes
features <- fread(
    file.path(matrix_dir, "features.tsv"),
    header = FALSE,
    data.table = FALSE
)

barcodes <- fread(
    file.path(matrix_dir, "barcodes.tsv"),
    header = FALSE,
    data.table = FALSE
)

# Validate matrix dimensions
stopifnot(nrow(mat_sparse) == nrow(features))
stopifnot(ncol(mat_sparse) == nrow(barcodes))

# Convert sparse matrix to dense matrix
mat <- as.matrix(mat_sparse)

# Assign feature and barcode names
colnames(mat) <- as.character(barcodes[[1]])

# Create output table
count_table <- data.frame(
    feature_id = as.character(features[[1]]),
    mat,
    check.names = FALSE
)

# Write tab-separated output
fwrite(
    count_table,
    file = output_file,
    sep = "\t",
    quote = FALSE
)

message("Wrote: ", output_file)
message("Dimensions: ", nrow(count_table), " features x ",
        ncol(count_table) - 1, " samples")
