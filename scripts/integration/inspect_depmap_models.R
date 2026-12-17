models <- read.csv("Model.csv", stringsAsFactors = FALSE)

# K562
cat("\n=== K562 ===\n")
print(models[
  grepl("K562", models$CellLineName, ignore.case = TRUE) |
  grepl("K562", models$StrippedCellLineName, ignore.case = TRUE),
  c("ModelID", "CellLineName", "DepmapModelType",
    "OncotreeLineage", "OncotreePrimaryDisease", "OncotreeSubtype")
])

# AML models
cat("\n=== Acute Myeloid Leukemia models ===\n")
aml <- models[
  grepl("Acute Myeloid Leukemia",
        models$OncotreePrimaryDisease, ignore.case = TRUE),
  c("ModelID", "CellLineName", "DepmapModelType",
    "OncotreeLineage", "OncotreePrimaryDisease", "OncotreeSubtype")
]

print(aml[order(aml$CellLineName), ], row.names = FALSE)

# Check the specific models we discussed
targets <- c("MOLM-13", "MV4-11", "THP-1", "OCI-AML2")

cat("\n=== Specific AML models ===\n")
for (target in targets) {
  result <- models[
    grepl(target, models$CellLineName, ignore.case = TRUE) |
    grepl(gsub("-", "", target), models$StrippedCellLineName,
          ignore.case = TRUE),
    c("ModelID", "CellLineName", "DepmapModelType",
      "OncotreePrimaryDisease", "OncotreeSubtype")
  ]
  if (nrow(result) > 0) print(result)
  else cat(target, ": not found\n")
}
