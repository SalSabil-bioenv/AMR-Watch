#!/usr/bin/env Rscript
# =============================================================
# AMR-Watch: Statistical Analysis & Publication Figures
# Stack: ggplot2, dplyr, tidyr, ape, ggtree, patchwork, svglite
# =============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(RColorBrewer)
  library(ape)
  library(ggtree)
  library(scales)
  library(patchwork)
})

cat("=== AMR-Watch R Analysis ===\n")

# --- Load Data (check.names = FALSE preserves "Drug Class") ---
amr  <- read.delim("results/amr/all_samples_AMR_genes.tsv", stringsAsFactors = FALSE, check.names = FALSE)
meta <- read.delim("data/metadata/sample_list.tsv", stringsAsFactors = FALSE, check.names = FALSE)
asm  <- read.delim("results/assembly_stats.tsv", stringsAsFactors = FALSE, check.names = FALSE)

cat(sprintf("OK: Loaded | AMR rows: %d | Samples: %d | Assemblies: %d\n",
            nrow(amr), nrow(meta), nrow(asm)))

dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)

# ============================================================
# FIGURE 1: AMR Gene Burden by Resistance Phenotype
# ============================================================
amr_counts <- amr %>%
  group_by(sample) %>%
  summarise(
    amr_gene_count = n_distinct(Best_Hit_ARO),
    perfect_hits   = sum(Cut_Off == "Perfect"),
    strict_hits    = sum(Cut_Off == "Strict"),
    .groups = "drop"
  ) %>%
  left_join(meta, by = c("sample" = "SRR_accession"))

phenotype_levels <- c("susceptible", "non-MDR", "ESBL", "MDR", "carbapenem-resistant", "XDR", "pan-drug resistant")
amr_counts$resistance_phenotype <- factor(
  amr_counts$resistance_phenotype,
  levels = phenotype_levels[phenotype_levels %in% amr_counts$resistance_phenotype]
)

p1 <- ggplot(amr_counts,
             aes(x = resistance_phenotype, y = amr_gene_count, fill = resistance_phenotype)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.65, width = 0.55) +
  geom_jitter(width = 0.14, size = 3.2, alpha = 0.95, color = "black", shape = 21) +
  scale_fill_brewer(palette = "Set2") +
  scale_y_continuous(breaks = pretty_breaks(n = 6)) +
  labs(
    title    = "AMR Gene Burden by Resistance Phenotype",
    subtitle = expression(italic("Klebsiella pneumoniae") ~ "clinical isolates (n = 10)"),
    x        = "Resistance Phenotype",
    y        = "Unique AMR Genes (CARD ARO)",
    caption  = "Source: NCBI SRA | RGI v6.0.8, CARD v4.0.2 | Perfect + Strict hits"
  ) +
  theme_classic(base_size = 13) +
  theme(
    legend.position = "none",
    plot.title      = element_text(face = "bold", size = 14),
    plot.subtitle   = element_text(color = "grey35"),
    axis.text.x     = element_text(angle = 20, hjust = 1, color = "black"),
    plot.caption    = element_text(color = "grey45", size = 8.5)
  )

ggsave("results/figures/fig1_amr_by_phenotype.png", p1, dpi = 300, width = 9, height = 6.5)
ggsave("results/figures/fig1_amr_by_phenotype.svg", p1, width = 9, height = 6.5)
cat("OK: Figure 1 saved -> results/figures/fig1_amr_by_phenotype.{png,svg}\n")

# ============================================================
# FIGURE 2: Assembly Quality Dashboard (N50 + Contigs)
# ============================================================
asm_meta <- asm %>% left_join(meta, by = c("sample" = "SRR_accession"))

p2a <- ggplot(asm_meta, aes(x = reorder(isolate_id, -N50_bp), y = N50_bp / 1000, fill = genome_size_Mb)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 100, linetype = "dashed", color = "#e41a1c", linewidth = 0.8) +
  annotate("text", x = nrow(asm_meta) - 1.2, y = 120,
           label = "N50 = 100 kb target", color = "#e41a1c", size = 3.2) +
  scale_fill_gradient(low = "#fee8c8", high = "#d73027", name = "Genome\nSize (Mb)") +
  labs(title = "Assembly Contiguity (N50)", x = NULL, y = "N50 (kb)") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

p2b <- ggplot(asm_meta, aes(x = reorder(isolate_id, -N50_bp), y = num_contigs, fill = GC_percent)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 500, linetype = "dashed", color = "#e41a1c", linewidth = 0.8) +
  scale_fill_gradient(low = "#2b83ba", high = "#abdda4", name = "GC (%)") +
  labs(title = "Contig Count (>=500 bp)", x = "Isolate ID", y = "Number of Contigs") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

p2 <- p2a / p2b + plot_annotation(
  title    = "De Novo Genome Assembly Quality Assessment",
  subtitle = expression(italic("K. pneumoniae") ~ "| SPAdes v4.3.0 (--isolate) | Contigs >= 500 bp"),
  theme    = theme(plot.title = element_text(face = "bold", size = 14))
)

ggsave("results/figures/fig2_assembly_quality.png", p2, dpi = 300, width = 10, height = 9)
ggsave("results/figures/fig2_assembly_quality.svg", p2, width = 10, height = 9)
cat("OK: Figure 2 saved -> results/figures/fig2_assembly_quality.{png,svg}\n")

# ============================================================
# FIGURE 3: Top 12 Drug Classes by Phenotype (Split Multi-Class Hits)
# ============================================================
if ("Drug Class" %in% colnames(amr)) {
  dc_split <- amr %>%
    separate_rows(`Drug Class`, sep = ";\\s*") %>%
    mutate(`Drug Class` = trimws(`Drug Class`)) %>%
    filter(`Drug Class` != "", !is.na(`Drug Class`))

  top_classes <- dc_split %>%
    count(`Drug Class`, sort = TRUE) %>%
    slice_head(n = 12) %>%
    pull(`Drug Class`)

  dc_summary <- dc_split %>%
    filter(`Drug Class` %in% top_classes) %>%
    left_join(meta, by = c("sample" = "SRR_accession")) %>%
    group_by(resistance_phenotype, `Drug Class`) %>%
    summarise(mean_genes = n_distinct(paste(sample, Best_Hit_ARO)) / n_distinct(sample), .groups = "drop")

  p3 <- ggplot(dc_summary,
               aes(x = reorder(`Drug Class`, mean_genes), y = mean_genes, fill = resistance_phenotype)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.72) +
    coord_flip() +
    scale_fill_brewer(palette = "Set1", name = "Phenotype") +
    labs(
      title    = "Mean AMR Gene Burden Across Top 12 Drug Classes",
      subtitle = "Multi-drug CARD annotations split into constituent classes (normalized per isolate)",
      x        = NULL,
      y        = "Mean Unique ARO Hits per Isolate"
    ) +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(face = "bold", size = 13.5))

  ggsave("results/figures/fig3_drug_class_by_phenotype.png", p3, dpi = 300, width = 11, height = 7)
  ggsave("results/figures/fig3_drug_class_by_phenotype.svg", p3, width = 11, height = 7)
  cat("OK: Figure 3 saved -> results/figures/fig3_drug_class_by_phenotype.{png,svg}\n")
}

# ============================================================
# FIGURE 4: Annotated rpoB Maximum-Likelihood Phylogeny
# ============================================================
tree_file <- "results/phylogeny/RAxML_bipartitions.AMR_WATCH"
if (file.exists(tree_file)) {
  tree <- read.tree(tree_file)
  meta_tree <- meta %>% mutate(tip_display = paste0(isolate_id, " | ", country, " (", year, ")"))
  max_x <- max(node.depth.edgelength(tree))
  if (max_x == 0) max_x <- 0.01

  p4 <- ggtree(tree, layout = "rectangular", linewidth = 0.7) %<+% meta_tree +
    geom_tiplab(aes(label = tip_display), size = 3.6, offset = max_x * 0.03) +
    geom_tippoint(aes(color = resistance_phenotype), size = 4.2) +
    geom_nodelab(
      aes(label = ifelse(!is.na(suppressWarnings(as.numeric(label))) &
                         suppressWarnings(as.numeric(label)) >= 70, label, "")),
      size = 2.9, color = "grey25", hjust = 1.25, vjust = -0.45
    ) +
    scale_color_brewer(palette = "Set1", name = "Resistance\nPhenotype") +
    xlim(0, max_x * 1.48) +
    labs(
      title    = expression(bold(italic("Klebsiella pneumoniae") ~ italic("rpoB") ~ "Maximum-Likelihood Phylogeny")),
      subtitle = "RAxML v8.2.13 (GTR+Gamma) | Node labels: rapid bootstrap support >= 70% (1,000 replicates)"
    ) +
    theme_tree2(base_size = 12) +
    theme(
      legend.position = "right",
      plot.title      = element_text(size = 13),
      plot.subtitle   = element_text(color = "grey35", size = 9.5)
    )

  ggsave("results/figures/fig4_phylogeny.png", p4, dpi = 300, width = 11.5, height = 7)
  ggsave("results/figures/fig4_phylogeny.svg", p4, width = 11.5, height = 7)
  cat("OK: Figure 4 saved -> results/figures/fig4_phylogeny.{png,svg}\n")
}

# ============================================================
# STATISTICAL TESTS (MDR/CRKP vs Susceptible)
# ============================================================
cat("\n=== Statistical Tests ===\n")

amr_counts$mdr_group <- ifelse(
  amr_counts$resistance_phenotype %in% c("MDR", "carbapenem-resistant", "XDR", "pan-drug resistant"),
  "MDR/CRKP", "Susceptible"
)

w_test <- wilcox.test(amr_gene_count ~ mdr_group, data = amr_counts, exact = TRUE)
cat(sprintf("Exact Wilcoxon rank-sum test (MDR/CRKP vs Susceptible):\n"))
cat(sprintf("  W = %.1f | exact two-sided p = %.4f\n", w_test$statistic, w_test$p.value))

cat("\nDescriptive statistics (Unique AMR genes):\n")
amr_counts %>%
  group_by(mdr_group) %>%
  summarise(
    n      = n(),
    mean   = round(mean(amr_gene_count), 2),
    median = median(amr_gene_count),
    sd     = round(sd(amr_gene_count), 2),
    min    = min(amr_gene_count),
    max    = max(amr_gene_count),
    .groups = "drop"
  ) %>%
  print()

stats_out <- amr_counts %>%
  select(sample, isolate_id, resistance_phenotype, country, year,
         amr_gene_count, perfect_hits, strict_hits, mdr_group)
write.table(stats_out, "results/amr_statistical_summary.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("\nOK: Statistical summary -> results/amr_statistical_summary.tsv\n")
cat("OK: All figures written to results/figures/\n")
