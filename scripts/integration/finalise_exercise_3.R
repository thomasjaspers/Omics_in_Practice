library(data.table)

x <- fread("exercise_3_prioritisation_provisional.tsv")

# Direct metabolic pathway or transport relevance
pathways <- data.table(
  Gene = c(
    "TFRC", "TFR2", "SHMT2", "GAMT", "DGUOK",
    "SLC29A1", "SLC7A5", "VDAC3", "STAR"
  ),
  Pathway_relevance_basis = c(
    "Iron uptake and iron homeostasis",
    "Iron homeostasis",
    "Mitochondrial one-carbon metabolism",
    "Creatine biosynthesis and methyl-group metabolism",
    "Mitochondrial nucleotide salvage",
    "Nucleoside transport and salvage",
    "Amino-acid transport",
    "Mitochondrial metabolite transport",
    "Cholesterol transport and steroid/lipid metabolism"
  )
)

x <- merge(x, pathways, by = "Gene", all.x = TRUE, sort = FALSE)

x[is.na(Pathway_relevance_basis),
  Pathway_relevance_basis := "No direct metabolic role assigned"]

x[, Pathway_relevance_points :=
    as.integer(Gene %in% pathways$Gene)]

# Calculate final score directly from all scoring components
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

x[, Final_priority_score := rowSums(.SD),
  .SDcols = score_columns]

# Sort by final score, retaining original Exercise 1 rank as tiebreaker
setorder(x, -Final_priority_score, Priority_rank)

# Select clean, teacher-facing columns
final <- x[, .(
  Final_rank = seq_len(.N),
  Gene,
  Final_priority_score,
  Epigenomic_support_points,
  TFOI_support_points,
  RNA_support_points,
  Protein_support_points,
  Concordance_points,
  Dependency_strength_points,
  Dependency_interpretation,
  Selectivity_points,
  Pathway_relevance_points,
  Pathway_relevance_basis,
  Ambiguity_penalty,
  Target_model_effect,
  Dependency_probability,
  Context_median,
  All_model_median,
  All_model_strong_fraction
)]

fwrite(final, "exercise_3_prioritisation_final.tsv", sep = "\t")

cat("\nFINAL SCORE DISTRIBUTION:\n")
print(final[, .N, by = Final_priority_score][order(-Final_priority_score)])

cat("\nFINAL PRIORITISED CANDIDATES:\n")
print(final[, .(
  Final_rank,
  Gene,
  Final_priority_score,
  Dependency_strength_points,
  Selectivity_points,
  Pathway_relevance_points
)])

cat("\nSaved: exercise_3_prioritisation_final.tsv\n")
