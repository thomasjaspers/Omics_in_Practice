library(data.table)
library(ggplot2)

# Input: previously generated integrated gene-level table
input_file <- "PBX2_ZBTB33_RNA_expression_comparison.tsv"

d <- fread(input_file)

# Check required columns
required <- c(
  "PBX2_status", "ZBTB33_status",
  "padj", "log2FoldChange"
)

missing <- setdiff(required, names(d))
if (length(missing) > 0) {
  stop("Missing columns: ", paste(missing, collapse = ", "))
}

# Only genes with an available adjusted p-value
d <- d[!is.na(padj)]
d[, significant := padj < 0.05]

# Analyse one transcription factor at a time
analyse_TF <- function(tf) {

  status_col <- paste0(tf, "_status")

  x <- d[, .(
    status = get(status_col),
    significant
  )]

  # Exclude ambiguous assignments
  x <- x[status %in% c("YES", "NO")]

  if (!all(c("YES", "NO") %in% unique(x$status))) {
    stop("Missing YES or NO group for ", tf)
  }

  # Count significantly and non-significantly expressed genes
  counts <- x[, .(
    n_genes = .N,
    significant_genes = sum(significant),
    non_significant_genes = sum(!significant)
  ), by = status]

  counts[, percentage := 100 * significant_genes / n_genes]

  counts[, association := fifelse(
    status == "YES",
    "Promoter-associated",
    "No promoter overlap"
  )]

  counts[, TFOI := tf]

  # Fisher's exact test: YES versus NO
  tab <- table(
    factor(x$status, levels = c("YES", "NO")),
    factor(x$significant, levels = c(TRUE, FALSE))
  )

  ft <- fisher.test(tab)

  stats <- data.table(
    TFOI = tf,
    yes_genes = sum(x$status == "YES"),
    no_genes = sum(x$status == "NO"),
    yes_significant = sum(x$status == "YES" & x$significant),
    no_significant = sum(x$status == "NO" & x$significant),
    odds_ratio = as.numeric(ft$estimate),
    fisher_p_value = ft$p.value
  )

  list(counts = counts, stats = stats)
}

# Run both analyses
pbx <- analyse_TF("PBX2")
zbt <- analyse_TF("ZBTB33")

plot_data <- rbindlist(list(pbx$counts, zbt$counts))
stats <- rbindlist(list(pbx$stats, zbt$stats))

# Adjust p-values for the two comparisons
stats[, BH_adjusted_p_value :=
        p.adjust(fisher_p_value, method = "BH")]

# Save numerical results
fwrite(
  plot_data,
  "PBX2_ZBTB33_figure_data.tsv",
  sep = "\t"
)

fwrite(
  stats,
  "PBX2_ZBTB33_clean_enrichment_statistics.tsv",
  sep = "\t"
)

# Format categories and panel order
plot_data[, association := factor(
  association,
  levels = c("Promoter-associated", "No promoter overlap")
)]

plot_data[, TFOI := factor(
  TFOI,
  levels = c("PBX2", "ZBTB33")
)]

# Plot
y_max <- max(plot_data$percentage, na.rm = TRUE)
y_limit <- max(40, ceiling((y_max + 12) / 10) * 10)

p <- ggplot(
  plot_data,
  aes(x = association, y = percentage, fill = association)
) +
  geom_col(width = 0.65) +

  geom_text(
    aes(label = sprintf("%.1f%%\nn = %s", percentage, n_genes)),
    vjust = -0.3,
    size = 3.8,
    lineheight = 0.95
  ) +

  facet_wrap(~TFOI, nrow = 1) +

  scale_y_continuous(
    limits = c(0, y_limit),
    breaks = seq(0, y_limit, by = 10),
    labels = function(x) paste0(x, "%"),
    expand = expansion(mult = c(0, 0.02))
  ) +

  labs(
    title = "Differential expression of TF-associated genes",
    subtitle = "K-562 cells | Day 4 versus day 0",
    x = NULL,
    y = "Significantly differentially expressed genes",
    fill = NULL,
    caption = paste(
      "Significance defined as adjusted p < 0.05.",
      "Ambiguous promoter assignments excluded.",
      "Fisher's exact test statistics are provided in the accompanying TSV."
    )
  ) +

  theme_classic(base_size = 12) +

  theme(
    legend.position = "none",
    strip.text = element_text(face = "bold", size = 13),
    plot.title = element_text(face = "bold", size = 15),
    axis.text.x = element_text(angle = 15, hjust = 1),
    plot.caption = element_text(size = 9, hjust = 0),
    plot.margin = margin(12, 15, 12, 12)
  )

# Save figure
ggsave(
  "PBX2_ZBTB33_differential_expression.png",
  plot = p,
  width = 9,
  height = 5.5,
  dpi = 300
)

ggsave(
  "PBX2_ZBTB33_differential_expression.pdf",
  plot = p,
  width = 9,
  height = 5.5
)

cat("\nENRICHMENT STATISTICS:\n")
print(stats)

cat("\nGROUP COUNTS:\n")
print(plot_data)

cat("\nSaved figures and tables in:\n")
cat(getwd(), "\n")
