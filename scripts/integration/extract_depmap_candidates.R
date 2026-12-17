library(data.table)

# Candidate genes
candidates <- fread("top30_multiomics_candidates.tsv")
genes <- unique(candidates$Gene)

# Selected DepMap models
models <- data.table(
  Cell_line = c("K-562", "MOLM-13", "MV4-11", "THP-1", "OCI-AML2"),
  ModelID = c(
    "ACH-000551", "ACH-000362", "ACH-000045",
    "ACH-000146", "ACH-000113"
  ),
  Disease = c("CML", "AML", "AML", "AML", "AML")
)

# Identify candidate columns from the CSV header
get_gene_columns <- function(file, genes) {
  header_line <- readLines(file, n = 1, warn = FALSE)
  cols <- strsplit(header_line, ",", fixed = TRUE)[[1]]
  cols <- gsub('^"|"$', "", cols)

  gene_names <- sub(" \\(.*$", "", cols)
  matched_positions <- which(gene_names %in% genes)

  missing <- setdiff(genes, gene_names)
  if (length(missing) > 0) {
    cat("\nNot found in", file, ":\n")
    print(missing)
  }

  list(gene_positions = matched_positions)
}

# Read only ModelID and candidate gene columns
read_depmap <- function(file, genes, model_ids) {
  info <- get_gene_columns(file, genes)
  selected_positions <- c(1, info$gene_positions)

  dat <- fread(
    file,
    select = selected_positions,
    check.names = FALSE
  )

  setnames(dat, 1, "ModelID")
  dat[, ModelID := as.character(ModelID)]

  dat[ModelID %in% model_ids]
}

cat("Reading Chronos gene-effect matrix...\n")
effect <- read_depmap(
  "CRISPRGeneEffect.csv", genes, models$ModelID
)

cat("Reading dependency probability matrix...\n")
dependency <- read_depmap(
  "CRISPRGeneDependency.csv", genes, models$ModelID
)

cat("Extracting candidate values...\n")

results <- list()
k <- 1

for (gene in genes) {
  effect_col <- names(effect)[
    sub(" \\(.*$", "", names(effect)) == gene
  ][1]

  dependency_col <- names(dependency)[
    sub(" \\(.*$", "", names(dependency)) == gene
  ][1]

  for (i in seq_len(nrow(models))) {
    model_id <- models$ModelID[i]

    effect_row <- effect[match(model_id, effect$ModelID)]
    dependency_row <- dependency[match(model_id, dependency$ModelID)]

    chronos <- if (!is.na(effect_col) &&
                   !is.na(effect_row$ModelID)) {
      as.numeric(effect_row[[effect_col]])
    } else {
      NA_real_
    }

    probability <- if (!is.na(dependency_col) &&
                       !is.na(dependency_row$ModelID)) {
      as.numeric(dependency_row[[dependency_col]])
    } else {
      NA_real_
    }

    results[[k]] <- data.table(
      Gene = gene,
      Cell_line = models$Cell_line[i],
      ModelID = model_id,
      Disease = models$Disease[i],
      Chronos = chronos,
      Dependency_probability = probability
    )
    k <- k + 1
  }
}

out <- rbindlist(results)

# Descriptive categories
out[, Chronos_category := fifelse(
  is.na(Chronos), "NA",
  fifelse(Chronos <= -1, "Strong",
          fifelse(Chronos <= -0.5, "Moderate", "Weak"))
)]

out[, Dependency_category := fifelse(
  is.na(Dependency_probability), "NA",
  fifelse(Dependency_probability >= 0.9, "High",
          fifelse(Dependency_probability >= 0.5,
                  "Intermediate", "Low"))
)]

# Add Exercise 1 ranking and score
out <- merge(
  out,
  candidates[, .(Gene, Priority_rank, Evidence_score)],
  by = "Gene",
  all.x = TRUE
)

setorder(out, Priority_rank, Cell_line)

fwrite(out, "depmap_top30_results.tsv", sep = "\t")

cat("\nExtraction complete.\n")
cat("Rows:", nrow(out), "\n")
cat("Genes:", uniqueN(out$Gene), "\n")
cat("Cell lines:", uniqueN(out$Cell_line), "\n")
cat("Output: depmap_top30_results.tsv\n")

cat("\nPreview:\n")
print(out[1:15])
