library(data.table)
library(ggplot2)

# Read the existing integrated table
d <- fread("PBX2_ZBTB33_RNA_expression_comparison.tsv")

# Select genes with confirmed promoter association
pbx <- d[
  PBX2_status == "YES" & !is.na(padj),
  .(TFOI = "PBX2", log2FC = log2FoldChange, padj)
]

zbt <- d[
  ZBTB33_status == "YES" & !is.na(padj),
  .(TFOI = "ZBTB33", log2FC = log2FoldChange, padj)
]

# Combine the two gene sets
x <- rbindlist(list(pbx, zbt))

# Classify expression changes
x[, expression := fcase(
  padj < 0.05 & log2FC > 0, "Upregulated",
  padj < 0.05 & log2FC < 0, "Downregulated",
  padj >= 0.05, "Not significant",
  default = NA_character_
)]

# Exclude any genes without a valid classification
x <- x[!is.na(expression)]

x[, expression := factor(
  expression,
  levels = c("Upregulated", "Downregulated", "Not significant")
)]

# Count genes in each category
counts <- x[, .(number_of_genes = .N),
            by = .(TFOI, expression)]

# Add categories with zero genes if necessary
all_groups <- CJ(
  TFOI = c("PBX2", "ZBTB33"),
  expression = levels(x$expression)
)

counts <- merge(
  all_groups,
  counts,
  by = c("TFOI", "expression"),
  all.x = TRUE
)

counts[is.na(number_of_genes), number_of_genes := 0]

# Print and save counts
cat("\nExpression categories:\n")
print(counts)

fwrite(counts, "PBX2_ZBTB33_expression_categories.tsv", sep = "\t")

# Total genes per transcription factor
totals <- counts[, .(total = sum(number_of_genes)), by = TFOI]

# Publication-style stacked bar chart
p <- ggplot(
  counts,
  aes(x = TFOI, y = number_of_genes, fill = expression)
) +
  geom_col(width = 0.6) +

  geom_text(
    aes(label = ifelse(number_of_genes > 0, number_of_genes, "")),
    position = position_stack(vjust = 0.5),
    colour = "white",
    fontface = "bold",
    size = 4
  ) +

  geom_text(
    data = totals,
    aes(x = TFOI, y = total, label = paste0("n = ", total)),
    inherit.aes = FALSE,
    vjust = -0.6,
    size = 4
  ) +

  scale_fill_manual(
    values = c(
      "Upregulated" = "#3B8C78",
      "Downregulated" = "#C66B5D",
      "Not significant" = "#AEB8C2"
    )
  ) +

  scale_y_continuous(
    expand = expansion(mult = c(0, 0.12))
  ) +

  labs(
    title = "Expression changes in PBX2- and ZBTB33-associated genes",
    subtitle = "K-562 cells, day 4 versus day 0",
    x = "Transcription factor",
    y = "Number of genes",
    fill = "Expression change",
    caption = paste(
      "Only genes with unambiguous promoter association were included.",
      "Differential expression defined as adjusted p < 0.05."
    )
  ) +

  theme_classic(base_size = 12) +

  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 11),
    legend.position = "right",
    plot.caption = element_text(size = 9, hjust = 0),
    axis.title = element_text(face = "bold")
  )

# Save PNG and PDF
ggsave(
  "PBX2_ZBTB33_expression_categories.png",
  p, width = 8, height = 5.5, dpi = 300
)

ggsave(
  "PBX2_ZBTB33_expression_categories.pdf",
  p, width = 8, height = 5.5
)

cat("\nFigures saved successfully.\n")
