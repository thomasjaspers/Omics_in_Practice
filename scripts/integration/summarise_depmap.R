library(data.table)

x <- fread("depmap_top30_results.tsv")

# Summarise dependency evidence by gene
summary <- x[, .(
  Evidence_score = first(Evidence_score),
  Priority_rank = first(Priority_rank),

  K562_Chronos = Chronos[Cell_line == "K-562"],
  K562_probability = Dependency_probability[Cell_line == "K-562"],

  AML_mean_Chronos = mean(Chronos[Disease == "AML"], na.rm = TRUE),
  AML_strong_Chronos = sum(Chronos[Disease == "AML"] <= -1, na.rm = TRUE),
  AML_high_probability = sum(
    Dependency_probability[Disease == "AML"] >= 0.9,
    na.rm = TRUE
  ),

  All5_strong_Chronos = sum(Chronos <= -1, na.rm = TRUE),
  All5_high_probability = sum(Dependency_probability >= 0.9, na.rm = TRUE),

  AML_lines_with_data = sum(!is.na(Chronos[Disease == "AML"]))
), by = Gene]

# Sort by the number of AML models showing dependency
setorder(summary, -AML_high_probability, -AML_strong_Chronos, Priority_rank)

fwrite(summary, "depmap_candidate_summary.tsv", sep = "\t")

cat("Summary written to depmap_candidate_summary.tsv\n\n")
print(summary)
