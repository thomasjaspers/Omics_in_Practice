library(data.table)

matrix_file  <- "results/umi_counts.txt"
barcode_file <- "/scratch/Omics_in_practice/data/BRBseq/barcode_samples.tsv"
out_file     <- "results/umi_counts_samples.txt"

count_table <- fread(matrix_file)
barcode_map <- fread(barcode_file)

barcode_cols <- names(count_table)[-1]
idx <- match(barcode_cols, barcode_map$Barcode)

if (anyNA(idx)) {
    stop("Some count matrix barcodes are missing from barcode_samples.tsv.")
}

sample_ids <- barcode_map$Sample[idx]

# Replace barcodes with sample numbers in the header
setnames(count_table, barcode_cols, as.character(sample_ids))

# Order columns by sample number (feature_id stays first)
setcolorder(count_table, c(names(count_table)[1], as.character(sort(sample_ids))))

fwrite(count_table, out_file, sep = "\t")
cat("Written:", out_file, "\n")
