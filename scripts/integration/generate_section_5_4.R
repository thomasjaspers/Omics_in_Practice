library(data.table)

# Candidate list and multi-omics evidence
candidates <- fread("top30_multiomics_candidates.tsv")

# Cell-line IDs
k562_id <- "ACH-000551"

aml_ids <- c(
  "ACH-000362",  # MOLM-13
  "ACH-000045",  # MV4-11
  "ACH-000146",  # THP-1
  "ACH-000113"   # OCI-AML2
)

# Read candidate columns from a DepMap matrix
read_candidate_matrix <- function(file, genes) {
  header <- readLines(file, n = 1, warn = FALSE)
  cols <- strsplit(header, ",", fixed = TRUE)[[1]]
  cols <- gsub('^"|"$', "", cols)

  gene_names <- sub(" \\(.*$", "", cols)

  positions <- vapply(genes, function(g) {
    found <- which(gene_names == g)
    if (length(found) == 0) NA_integer_ else found[1]
  }, integer(1))

  missing <- genes[is.na(positions)]

  if (length(missing) > 0) {
    cat("\nMissing genes in", file, ":\n")
    print(missing)
  }

  valid <- !is.na(positions)

  # Select the ModelID column and the matching gene columns
  selected_positions <- as.integer(c(1L, positions[valid]))

  dat <- fread(
    file,
    select = selected_positions,
    check.names = FALSE
  )

  setnames(dat, 1, "ModelID")
  dat[, ModelID := as.character(ModelID)]

  # Rename selected gene columns in the same order as selected_positions
  setnames(dat, seq_len(ncol(dat))[-1], genes[valid])

  dat
}

cat("Reading full Chronos matrix...\n")
effect <- read_candidate_matrix(
  "CRISPRGeneEffect.csv", candidates$Gene
)

cat("Reading dependency probability matrix...\n")
dependency <- read_candidate_matrix(
  "CRISPRGeneDependency.csv", candidates$Gene
)

# Extract the relevant model rows
k562_effect <- effect[ModelID == k562_id]
aml_effect <- effect[ModelID %in% aml_ids]
k562_dependency <- dependency[ModelID == k562_id]

# Build one output row per gene
results <- rbindlist(lapply(candidates$Gene, function(gene) {

  k562_score <- if (gene %in% names(effect)) {
    as.numeric(k562_effect[[gene]][1])
  } else NA_real_

  k562_prob <- if (gene %in% names(dependency)) {
    as.numeric(k562_dependency[[gene]][1])
  } else NA_real_

  aml_values <- if (gene %in% names(aml_effect)) {
    as.numeric(aml_effect[[gene]])
  } else numeric(0)

  all_values <- if (gene %in% names(effect)) {
    as.numeric(effect[[gene]])
  } else numeric(0)

  aml_median <- if (sum(!is.na(aml_values)) > 0) {
    median(aml_values, na.rm = TRUE)
  } else NA_real_

  all_median <- if (sum(!is.na(all_values)) > 0) {
    median(all_values, na.rm = TRUE)
  } else NA_real_

  all_strong_fraction <- if (sum(!is.na(all_values)) > 0) {
    mean(all_values <= -1, na.rm = TRUE)
  } else NA_real_

  data.table(
    Gene = gene,
    Target_model_effect = k562_score,
    Dependency_probability = k562_prob,
    Context_median = aml_median,
    All_model_median = all_median,
    All_model_strong_fraction = all_strong_fraction
  )
}))

# Add the multi-omics pattern and original ranking
results <- merge(
  results,
  candidates[, .(
    Gene,
    Priority_rank,
    Multiomics_pattern = evidence_pattern
  )],
  by = "Gene",
  all.x = TRUE
)

# Interpret selectivity using both the selected context and full panel
results[, Selectivity_interpretation := fcase(
  is.na(Target_model_effect) | is.na(Context_median) |
    is.na(All_model_median), "Insufficient data",

  All_model_strong_fraction >= 0.5,
    "Broad dependency across DepMap",

  Target_model_effect <= -1 & Context_median <= -1,
    "Shared K-562 and AML dependency",

  Target_model_effect > -0.5 & Context_median <= -1,
    "AML-context dependency",

  Target_model_effect <= -1 & Context_median > -0.5,
    "K-562-selective dependency",

  Target_model_effect > -0.5 & Context_median > -0.5,
    "No strong dependency in selected models",

  default = "Mixed or intermediate dependency"
)]

setorder(results, Priority_rank)

# Add the comparison caveat
results[, Caveat :=
  "RNA: 4d vs 0h; protein: DMSO-drug vs DMSO. Cross-assay comparability is assumed, not confirmed."
]

final_table <- results[, .(
  Gene,
  Multiomics_pattern,
  Target_model_effect = round(Target_model_effect, 3),
  Dependency_probability = round(Dependency_probability, 3),
  Context_median = round(Context_median, 3),
  All_model_median = round(All_model_median, 3),
  Selectivity_interpretation,
  Caveat
)]

fwrite(
  final_table,
  "section_5_4_candidate_dependencies.tsv",
  sep = "\t"
)

fwrite(results, "section_5_4_candidate_dependencies.tsv", sep = "\t")

cat("\nSection 5.4 table created.\n")
cat("Genes:", nrow(results), "\n")
cat("Output: section_5_4_candidate_dependencies.tsv\n\n")

print(results)