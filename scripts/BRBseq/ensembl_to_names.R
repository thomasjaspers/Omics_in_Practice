library(data.table)

file      <- "results/umi_counts_samples.txt"
map_file  <- "/scratch/Omics_in_practice/genomes/GRCh38/gene_id2name.tsv"
feat_file <- "results/starsolo/Solo.out/Gene/raw/features.tsv"

dt <- fread(file, header = TRUE)

if (names(dt)[1] != "feature_id") {
    stop("First column is not 'feature_id'. Run rename_barcodes.R first.")
}

strip_version <- function(x) sub("\\.[0-9]+$", "", x)

ids_full <- as.character(dt[[1]])
ids      <- strip_version(ids_full)

# Mapping 1: gene_id2name.tsv (detect which column holds the Ensembl IDs)
map      <- fread(map_file, header = FALSE)
id_col   <- which.max(sapply(map, function(col) sum(strip_version(as.character(col)) %in% ids)))
name_col <- setdiff(seq_len(ncol(map)), id_col)[1]

map_ids   <- strip_version(as.character(map[[id_col]]))
map_names <- as.character(map[[name_col]])

new_names <- map_names[match(ids, map_ids)]

# Mapping 2: features.tsv fills in what is still missing
feat    <- fread(feat_file, header = FALSE)
missing <- is.na(new_names) | new_names == ""
new_names[missing] <- as.character(feat[[2]])[match(ids_full[missing], feat[[1]])]

# Keep the Ensembl ID where no name was found
unmapped <- is.na(new_names) | new_names == ""
new_names[unmapped] <- ids_full[unmapped]

# Make duplicate names unique by appending the Ensembl ID
dup <- new_names %in% new_names[duplicated(new_names)]
new_names[dup] <- paste0(new_names[dup], "_", ids_full[dup])

cat("Genes:", length(new_names), "\n")
cat("Mapped to a name:", sum(!unmapped), "\n")
cat("Kept as Ensembl ID:", sum(unmapped), "\n")
cat("Made unique (duplicate names):", sum(dup), "\n")

set(dt, j = 1L, value = new_names)
setnames(dt, 1, "gene")

fwrite(dt, file, sep = "\t")
cat("Overwritten:", file, "\n")
