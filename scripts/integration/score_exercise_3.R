library(data.table)

# --------------------------------------------------
# 1. Load the top 30 multi-omics candidates
# --------------------------------------------------

candidates <- fread("top30_multiomics_candidates.tsv")

# --------------------------------------------------
# 2. Load histone-mark evidence
# --------------------------------------------------

histone <- fread("histone_support_top30.tsv")

# --------------------------------------------------
# 3. Load DepMap results
# --------------------------------------------------

depmap <- fread("section_5_4_candidate_dependencies.tsv")

# --------------------------------------------------
# 4. Merge all evidence
# --------------------------------------------------

x <- merge(
  candidates,
  histone,
  by = c("Gene", "Ensembl_ID", "Priority_rank"),
  all.x = TRUE
)

x <- merge(
  x,
  depmap[, .(
    Gene,
    Target_model_effect,
    Dependency_probability,
    Context_median,
    All_model_median,
    All_model_strong_fraction
  )],
  by = "Gene",
  all.x = TRUE
)

# --------------------------------------------------
# 5. Score individual evidence components
# --------------------------------------------------

# Epigenomic support: at least one histone peak
x[, Epigenomic_support_points :=
    as.integer(Epigenomic_support == 1)]

# TFOI support: unambiguous ZBTB33 promoter evidence
x[, TFOI_support_points :=
    as.integer(
      ZBTB33_promoter_status == "YES" &
      ZBTB33_unambiguous_promoter_peaks > 0
    )]

# RNA support
x[, RNA_support_points :=
    as.integer(!is.na(rna_padj) & rna_padj < 0.05)]

# Protein support
x[, Protein_support_points :=
    as.integer(!is.na(protein_padj) & protein_padj < 0.05)]

# Cross-layer concordance
x[, Concordance_points :=
    as.integer(
      RNA_support_points == 1 &
      Protein_support_points == 1 &
      RNA_direction == Protein_direction
    )]

# --------------------------------------------------
# 6. DepMap dependency strength
# --------------------------------------------------

x[, Dependency_strength_points := fcase(
  !is.na(Target_model_effect) &
    !is.na(Dependency_probability) &
    Target_model_effect <= -1 &
    Dependency_probability >= 0.9, 2L,

  !is.na(Target_model_effect) &
    !is.na(Dependency_probability) &
    (Target_model_effect <= -0.5 |
     Dependency_probability >= 0.5), 1L,

  default = 0L
)]

# --------------------------------------------------
# 7. Selectivity
# --------------------------------------------------

# Operational definition:
# K-562 strong dependency, but fewer than 50% of all
# DepMap models show a strong Chronos dependency.

x[, Selectivity_points := as.integer(
  !is.na(Target_model_effect) &
  !is.na(All_model_strong_fraction) &
  Target_model_effect <= -1 &
  All_model_strong_fraction < 0.5
)]

# --------------------------------------------------
# 8. Pathway relevance
# --------------------------------------------------

# To be updated after Exercise 4
x[, Pathway_relevance_points := 0L]

# --------------------------------------------------
# 9. Ambiguity penalty
# --------------------------------------------------

x[, Ambiguity_penalty := fifelse(
  ZBTB33_promoter_status == "AMBIG" |
    (RNA_support_points == 1 &
     Protein_support_points == 1 &
     RNA_direction != Protein_direction),
  -1L,
  0L
)]

# --------------------------------------------------
# 10. Calculate total priority score
# --------------------------------------------------

score_columns <- c(
  "Epigenomic_support_points",
  "TFOI_support_points",
  "RNA_support_points",
  "Protein_support_points",
  "Concordance_points",
  "Dependency_strength_points",
  "Selectivity_points",
  "Pathway_relevance_points",
  "Ambiguity_penalty"
)

x[, Priority_score := rowSums(.SD, na.rm = TRUE),
  .SDcols = score_columns]

# --------------------------------------------------
# 11. Add interpretation
# --------------------------------------------------

x[, Dependency_interpretation := fcase(
  Dependency_strength_points == 2,
    "Strong K-562 dependency",
  Dependency_strength_points == 1,
    "Moderate K-562 dependency",
  default = "Weak K-562 dependency"
)]

# --------------------------------------------------
# 12. Export transparent scoring table
# --------------------------------------------------

setorder(x, -Priority_score, Priority_rank)

output <- x[, .(
  Gene,
  Priority_rank,
  Epigenomic_support_points,
  TFOI_support_points,
  RNA_support_points,
  Protein_support_points,
  Concordance_points,
  Dependency_strength_points,
  Dependency_interpretation,
  Selectivity_points,
  Pathway_relevance_points,
  Ambiguity_penalty,
  Priority_score,
  Target_model_effect,
  Dependency_probability,
  Context_median,
  All_model_median,
  All_model_strong_fraction
)]

fwrite(
  output,
  "exercise_3_prioritisation_provisional.tsv",
  sep = "\t"
)

cat("\nExercise 3 provisional scoring completed.\n")
cat("Output: exercise_3_prioritisation_provisional.tsv\n\n")

print(output)
