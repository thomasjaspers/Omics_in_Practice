library(data.table)

x <- fread("exercise_3_prioritisation_provisional.tsv")

metabolic_genes <- c(
  "TFRC", "TFR2", "SHMT2", "GAMT", "DGUOK",
  "SLC29A1", "SLC7A5", "VDAC3", "STAR"
)

x[, Pathway_relevance_points :=
    as.integer(Gene %in% metabolic_genes)]

# Recalculate total score, replacing the previous zero
x[, Priority_score_final :=
    Priority_score + Pathway_relevance_points]

setorder(x, -Priority_score_final, -Priority_score, Priority_rank)

fwrite(
  x,
  "exercise_3_prioritisation_final.tsv",
  sep = "\t"
)

cat("Final Exercise 3 scores:\n\n")

print(x[, .(
  Gene,
  Priority_rank,
  Dependency_strength_points,
  Selectivity_points,
  Pathway_relevance_points,
  Priority_score_final
)])
