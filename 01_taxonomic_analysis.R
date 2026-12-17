# =============================================================================
# 16S rRNA microbiome analysis in R
# Curated portfolio version of research scripts from Cabello-Aleman et al. (2026)
# Microbial Ecology, 89:219 | https://doi.org/10.1007/s00248-026-02875-3
# Original study: Lucía Cabello-Alemán and co-authors.
#
# This script illustrates selected downstream taxonomic analyses from the
# original research code. It is not a verified reproduction of the publication.
# The original intermediate data are not included. Raw sequence processing,
# rarefaction, PCoA, PERMANOVA and LEfSe are not implemented here.
#
# Run from the repository root, after installing the required R packages:
# microeco, file2meco, dplyr, tidyr, tibble, vegan, ggplot2, broom,
# multcompView, pheatmap and RColorBrewer.
# The paper used R 4.4 and microeco 1.8.0. Other dependency versions
# have not been reconstructed. QIIME 2 import may require Bioconductor
# dependencies such as rhdf5 and Biostrings (see file2meco documentation).
#
# Expected inputs:
# data/feature-table.qza          : ASV count table (organelle reads removed)
# data/taxonomy.qza               : ASV taxonomic assignments
# data/rooted-tree.qza            : rooted phylogenetic tree
# data/representative-sequences.qza : representative ASV sequences
# data/metadata.csv               : semicolon-delimited CSV; first column is
#                                   sample ID; columns: name, region, land.
#
# For this simplified workflow, supply a preprocessed, comparable integer
# count table with one column per biological sediment sample. The metadata
# field 'name' must uniquely identify that biological sample.
# Do not treat sequencing replicates as independent observations. This script
# does not reconstruct the original filtering, rarefaction or replicate
# averaging procedure. Land-use tests should be interpreted cautiously given
# the limited independent replication in the study.
# =============================================================================

# 1. Packages and file paths ---------------------------------------------------
library(microeco)
library(file2meco)
library(dplyr)
library(tidyr)
library(tibble)
library(vegan)
library(ggplot2)
library(broom)
library(multcompView)
library(pheatmap)
library(RColorBrewer)

data_dir <- "data"
output_dir <- "results"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

input <- c(
  table = file.path(data_dir, "feature-table.qza"),
  taxonomy = file.path(data_dir, "taxonomy.qza"),
  tree = file.path(data_dir, "rooted-tree.qza"),
  sequences = file.path(data_dir, "representative-sequences.qza"),
  metadata = file.path(data_dir, "metadata.csv")
)

missing_files <- input[!file.exists(input)]
if (length(missing_files) > 0) {
  stop("Missing input files: ", paste(missing_files, collapse = ", "))
}

# 2. Import QIIME 2 artifacts and metadata --------------------------------------
metadata <- read.csv2(input[["metadata"]], row.names = 1,
                      check.names = FALSE, stringsAsFactors = FALSE)

required_columns <- c("name", "region", "land")
stopifnot(all(required_columns %in% names(metadata)))
stopifnot(!anyNA(metadata[required_columns]))
stopifnot(all(vapply(metadata[required_columns],
                     function(x) all(nzchar(trimws(as.character(x)))), logical(1))))

microbiome <- qiime2meco(
  input[["table"]],
  sample_table = metadata,
  taxonomy_table = input[["taxonomy"]],
  phylo_tree = input[["tree"]],
  rep_fasta = input[["sequences"]],
  auto_tidy = TRUE
)

# ASVs in rows, samples in columns.
counts <- as.matrix(microbiome$otu_table)
taxonomy <- as.data.frame(microbiome$tax_table)
stopifnot(all(colnames(counts) %in% rownames(microbiome$sample_table)))
metadata <- microbiome$sample_table[colnames(counts), , drop = FALSE]

stopifnot(nrow(counts) > 0, ncol(counts) > 1)
stopifnot(identical(colnames(counts), rownames(metadata)))
stopifnot(all(rownames(counts) %in% rownames(taxonomy)))
stopifnot(is.numeric(counts), all(is.finite(counts)), all(counts >= 0),
          all(colSums(counts) > 0), all(counts == floor(counts)))

# Prevent technical sequencing replicates from being analysed as independent.
if (anyDuplicated(metadata$name)) {
  stop("Provide one count-table column per biological sample (unique 'name').")
}

# 3. Taxonomic assignment and family-level composition ------------------------
ranks <- intersect(c("Kingdom", "Phylum", "Class", "Order",
                     "Family", "Genus", "Species"), names(taxonomy))

assigned <- data.frame(
  Rank = ranks,
  ASVs = vapply(ranks, function(rank) {
    x <- trimws(as.character(taxonomy[[rank]]))
    sum(!is.na(x) & nzchar(x) & !grepl("^[a-zA-Z]__$", x))
  }, integer(1))
)
write.csv(assigned, file.path(output_dir, "taxonomic_assignments.csv"),
          row.names = FALSE)

# Relative abundance barplots by region and land use (family level).
for (group in c("region", "land")) {
  composition <- trans_abund$new(
    dataset = microbiome, taxrank = "Family",
    show = 0.0001, ntaxa = 50, groupmean = group,
    group_morestats = FALSE, delete_taxonomy_lineage = TRUE,
    delete_taxonomy_prefix = TRUE, use_percentage = TRUE
  )
  p <- composition$plot_bar(
    color_values = RColorBrewer::brewer.pal(8, "Dark2"),
    bar_full = TRUE, others_color = "grey90"
  )
  ggsave(file.path(output_dir, paste0("composition_", group, ".png")),
         plot = p, width = 10, height = 6, dpi = 300)
}

# 4. Shared and exclusive ASVs -------------------------------------------------
# Venn diagrams compare ASV occurrence among groups, not per-sample prevalence.
for (group in c("region", "land")) {
  merged <- microbiome$merge_samples(group = group)
  venn <- trans_venn$new(merged, ratio = "seqratio")
  print(venn$plot_venn())
}

# 5. Alpha diversity -----------------------------------------------------------
# vegan expects samples in rows. Compute the indices directly rather than
# relying on the missing intermediate AlphaIndexAll object in the original code.
sample_counts <- t(counts)
richness <- vegan::estimateR(sample_counts)

alpha <- data.frame(
  sample = rownames(sample_counts),
  Observed = vegan::specnumber(sample_counts),
  Shannon = vegan::diversity(sample_counts, index = "shannon"),
  Simpson = vegan::diversity(sample_counts, index = "simpson"),
  Chao1 = as.numeric(richness["S.chao1", rownames(sample_counts)]),
  ACE = as.numeric(richness["S.ACE", rownames(sample_counts)])
)

alpha_long <- alpha %>%
  pivot_longer(-sample, names_to = "Measure", values_to = "Value") %>%
  left_join(
    data.frame(sample = rownames(metadata), metadata[, c("region", "land")]),
    by = "sample"
  )
write.csv(alpha_long, file.path(output_dir, "alpha_diversity.csv"),
          row.names = FALSE)

# ANOVA and Tukey HSD for each diversity metric, separately by region and land.
# The publication focused on Observed, Shannon and Chao1.
# Simpson and ACE were also present in the original exploratory script.
analyse_alpha <- function(alpha_data, group) {
  df <- alpha_data
  df$Group <- factor(df[[group]])
  df <- df[is.finite(df$Value), ]
  anova_list <- list()
  tukey_list <- list()
  letters_list <- list()

  for (metric in unique(df$Measure)) {
    subset_df <- droplevels(df[df$Measure == metric, ])
    if (nlevels(subset_df$Group) < 2 ||
        nrow(subset_df) <= nlevels(subset_df$Group)) {
      warning("Insufficient data for ", metric, " by ", group)
      next
    }

    model <- aov(Value ~ Group, data = subset_df)
    anova_list[[metric]] <- broom::tidy(model) %>%
      filter(term == "Group") %>%
      mutate(Measure = metric)

    tukey <- TukeyHSD(model)$Group
    tukey_list[[metric]] <- as.data.frame(tukey) %>%
      rownames_to_column("Comparison") %>%
      mutate(Measure = metric)

    if (all(is.finite(tukey[, "p adj"]))) {
      letters <- multcompLetters(tukey[, "p adj"])$Letters
      letters_list[[metric]] <- data.frame(
        Group = names(letters), Letters = unname(letters), Measure = metric
      )
    }
  }

  anova_results <- bind_rows(anova_list)
  tukey_results <- bind_rows(tukey_list)
  letters <- bind_rows(letters_list)
  write.csv(anova_results, file.path(output_dir, paste0("anova_", group, ".csv")),
            row.names = FALSE)
  write.csv(tukey_results, file.path(output_dir, paste0("tukey_", group, ".csv")),
            row.names = FALSE)

  p <- ggplot(df, aes(x = Group, y = Value, fill = Group)) +
    geom_boxplot(color = "black") +
    facet_wrap(~Measure, scales = "free_y") +
    theme_minimal() +
    labs(x = group, y = "Diversity index") +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 45, hjust = 1))

  if (nrow(letters) > 0) {
    positions <- df %>%
      group_by(Measure, Group) %>%
      summarise(y = max(Value), .groups = "drop") %>%
      mutate(y = y + 0.05 * pmax(abs(y), 1)) %>%
      left_join(letters, by = c("Measure", "Group")) %>%
      filter(!is.na(Letters))
    p <- p + geom_text(data = positions, aes(x = Group, y = y, label = Letters),
                       inherit.aes = FALSE, fontface = "bold")
  }

  ggsave(file.path(output_dir, paste0("alpha_", group, ".png")),
         plot = p, width = 10, height = 6, dpi = 300)
}

analyse_alpha(alpha_long, "region")
analyse_alpha(alpha_long, "land")

# 6. Heatmap of the ten most abundant bacterial families ------------------------
# As in the original exploratory heatmap code, remove unclassified families
# before computing relative abundance (denominator = classified reads only).
# This is not necessarily the same denominator used in the published Figure 2.
stopifnot("Family" %in% names(taxonomy))
family <- trimws(as.character(taxonomy[rownames(counts), "Family"]))
family <- sub("^f__", "", family)
classified <- !is.na(family) & nzchar(family) &
  tolower(family) != "unclassified"

stopifnot(any(classified))
family_counts <- rowsum(counts[classified, , drop = FALSE],
                        group = family[classified])
stopifnot(all(colSums(family_counts) > 0))

relative_abundance <- sweep(family_counts, 2, colSums(family_counts), "/") * 100
top_families <- head(names(sort(rowSums(relative_abundance),
                               decreasing = TRUE)), 10)
heatmap_matrix <- relative_abundance[top_families, , drop = FALSE]
annotations <- metadata[colnames(heatmap_matrix), c("region", "land"), drop = FALSE]
stopifnot(identical(colnames(heatmap_matrix), rownames(annotations)))

pheatmap(
  heatmap_matrix,
  cluster_rows = FALSE,
  cluster_cols = TRUE,
  annotation_col = annotations,
  scale = "none",
  color = colorRampPalette(c("purple", "pink", "yellow", "gray20"))(50),
  main = "Relative abundance of top bacterial families (%)",
  filename = file.path(output_dir, "top_families_heatmap.png"),
  width = 10, height = 8
)

# Record installed package versions for future reproducibility.
capture.output(sessionInfo(), file = file.path(output_dir, "session_info.txt"))
