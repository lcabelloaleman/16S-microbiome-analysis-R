# =============================================================================
# PICRUSt2 downstream functional analysis in R
# Curated portfolio version of research scripts from Cabello-Aleman et al. (2026)
# Microbial Ecology, 89:219 | https://doi.org/10.1007/s00248-026-02875-3
# Original study: Lucía Cabello-Alemán and co-authors.
#
# This script analyses predicted KEGG Ortholog (KO) abundances, focusing on
# nitrogen-cycling potential. It does NOT run the PICRUSt2 prediction itself.
# Predicted functions do not represent measured gene abundance, expression
# or nitrogen transformation rates.
#
# This is a simplified demonstration, not a verified reproduction of the paper.
# The original intermediate data and full software environment are unavailable.
# The exploratory gene-environment correlation block was omitted because its
# input matrices were not defined in the supplied script.
#
# Required R packages:
# readxl, dplyr, stringr, stringi, pheatmap, RColorBrewer, ggpicrust2,
# MicrobiomeStat. The paper used ggpicrust2 2.5.2 and PICRUSt2 2.6.3.
#
# Run from the repository root. Expected inputs:
# data/picrust2_nitrogen_kos.xlsx : first column = KO ID; remaining columns =
#   sample IDs containing non-negative predicted KO abundances (nitrogen subset).
# data/nitrogen_ko_annotations.xlsx : first column = KO ID; second = gene name.
# data/picrust2_metadata.csv : semicolon-delimited CSV with columns
#   sample_name (sequencing replicate ID), name (biological sediment sample ID),
#   region, land; optional site (stream ID for site-level heatmap).
#
# Technical replicates are averaged by biological sample before testing in this
# adaptation, rather than testing sequencing replicates as independent samples.
# Site averaging is optional and used only for the heatmap. The original paper's
# limited independent stream-level replication warrants caution for land-use
# comparisons. Review the design before applying these tests to other datasets.
# =============================================================================

# 1. Packages and settings -----------------------------------------------------
suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(stringr)
  library(stringi)
  library(pheatmap)
  library(RColorBrewer)
  library(ggpicrust2)
  library(MicrobiomeStat)
})

data_dir <- "data"
output_dir <- file.path("results", "functional")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

group_field <- "region"  # Choose "region" or "land".
max_genes <- 30L

inputs <- c(
  abundance = file.path(data_dir, "picrust2_nitrogen_kos.xlsx"),
  annotation = file.path(data_dir, "nitrogen_ko_annotations.xlsx"),
  metadata = file.path(data_dir, "picrust2_metadata.csv")
)
stopifnot(group_field %in% c("region", "land"))
if (any(!file.exists(inputs))) {
  stop("Missing input files: ", paste(inputs[!file.exists(inputs)], collapse = ", "))
}

# 2. Helper functions ----------------------------------------------------------
normalize_ko <- function(x) {
  x <- sub("^ko:", "", trimws(as.character(x)), ignore.case = TRUE)
  str_extract(str_to_upper(x), "K[0-9]{5}")
}

normalize_sample <- function(x) {
  x <- stringi::stri_trans_nfc(trimws(as.character(x)))
  gsub(",", ".", x, fixed = TRUE)
}

# Average abundance profiles of replicates sharing a biological sample or site.
collapse_by_group <- function(mat, groups) {
  indices <- split(seq_along(groups), groups)
  result <- do.call(cbind, lapply(indices, function(i) {
    rowMeans(mat[, i, drop = FALSE])
  }))
  dimnames(result) <- list(rownames(mat), names(indices))
  result
}

# Check that a group has consistent metadata before collapsing its samples.
collapse_metadata <- function(meta, group, fields) {
  collapsed <- lapply(split(seq_len(nrow(meta)), group), function(i) {
    x <- meta[i, fields, drop = FALSE]
    if (any(vapply(x, function(y) length(unique(y)) != 1L, logical(1)))) {
      stop("Conflicting metadata for group: ", group[i[1]])
    }
    x[1, , drop = FALSE]
  })
  result <- do.call(rbind, collapsed)
  result$sample <- names(collapsed)
  rownames(result) <- result$sample
  result
}

# 3. Import and clean metadata and KO abundances -------------------------------
metadata <- read.csv2(inputs[["metadata"]], check.names = FALSE,
                      stringsAsFactors = FALSE)
required <- c("sample_name", "name", "region", "land")
stopifnot(all(required %in% names(metadata)))

fields <- c(required, if ("site" %in% names(metadata)) "site")
metadata[fields] <- lapply(metadata[fields], function(x) trimws(as.character(x)))
metadata$sample_name <- normalize_sample(metadata$sample_name)
stopifnot(!anyNA(metadata[fields]), !anyDuplicated(metadata$sample_name),
          all(vapply(metadata[fields], function(x) all(nzchar(x)), logical(1))))

raw <- read_excel(inputs[["abundance"]], .name_repair = "minimal")
stopifnot(ncol(raw) >= 2)
ko_ids <- normalize_ko(raw[[1]])
sample_ids <- normalize_sample(names(raw)[-1])
stopifnot(!anyNA(ko_ids), !anyDuplicated(ko_ids),
          !anyNA(sample_ids), all(nzchar(sample_ids)), !anyDuplicated(sample_ids))

abundance <- as.matrix(as.data.frame(lapply(raw[-1], function(x) {
  suppressWarnings(as.numeric(as.character(x)))
})))
dimnames(abundance) <- list(ko_ids, sample_ids)

# Missing or invalid values cannot automatically be interpreted as absences.
# The original exploratory code replaced NA with zero; here explicit zero
# abundances are required, so parsing errors and missing data remain visible.
if (any(!is.finite(abundance)) || any(abundance < 0)) {
  stop("KO abundances must be finite and non-negative; review missing values.")
}

# Match abundance columns to metadata rows. Do not silently drop samples.
if (!setequal(colnames(abundance), metadata$sample_name)) {
  stop("Sample IDs in the abundance table and metadata do not match.")
}
metadata <- metadata[match(colnames(abundance), metadata$sample_name), , drop = FALSE]
stopifnot(identical(colnames(abundance), metadata$sample_name))

abundance <- abundance[rowSums(abundance) > 0, , drop = FALSE]
stopifnot(nrow(abundance) > 0)

annotations <- read_excel(inputs[["annotation"]])
stopifnot(ncol(annotations) >= 2)
ko_names <- data.frame(KO = normalize_ko(annotations[[1]]),
                       Gene = trimws(as.character(annotations[[2]])))
ko_names <- ko_names[!is.na(ko_names$KO) & !duplicated(ko_names$KO), ]
gene_map <- setNames(ko_names$Gene, ko_names$KO)

# 4. Average technical sequencing replicates ----------------------------------
sample_fields <- c("region", "land", if ("site" %in% names(metadata)) "site")
abund_sample <- collapse_by_group(abundance, metadata$name)
meta_sample <- collapse_metadata(metadata, metadata$name, sample_fields)
meta_sample <- meta_sample[colnames(abund_sample), , drop = FALSE]
stopifnot(identical(colnames(abund_sample), meta_sample$sample),
          all(colSums(abund_sample) > 0))

meta_sample[[group_field]] <- factor(meta_sample[[group_field]])
group <- meta_sample[[group_field]]
if (nlevels(group) < 2L || any(table(group) < 2L)) {
  stop("At least two groups with two biological samples each are required.")
}

write.csv(abund_sample, file.path(output_dir, "ko_abundance_by_sample.csv"))
write.csv(meta_sample, file.path(output_dir, "aligned_metadata.csv"), row.names = FALSE)

# 5. Exploratory Kruskal-Wallis tests with FDR correction -----------------------
# As in the original code, this ranking is used for heatmap feature selection.
# It is separate from LinDA (below). A selected KO is not necessarily significant.
p_values <- apply(abund_sample, 1, function(x) {
  if (length(unique(x)) < 2L) return(NA_real_)
  kruskal.test(x ~ group)$p.value
})

kw_results <- data.frame(
  KO = rownames(abund_sample),
  p_value = as.numeric(p_values),
  q_value = p.adjust(p_values, method = "fdr")
)
kw_results <- kw_results[is.finite(kw_results$q_value), ]
kw_results <- kw_results[order(kw_results$q_value, kw_results$p_value), ]
write.csv(kw_results, file.path(output_dir, paste0("kruskal_wallis_", group_field, ".csv")),
          row.names = FALSE)

# 6. Nitrogen-cycle functional annotation -------------------------------------
# KO groups transcribed from the original exploratory script; review against
# the published annotations and current KEGG definitions before reuse.
modules <- list(
  Nitrification = c("K10944", "K10945", "K10946"),
  NO3_respiration = c("K00370", "K00371", "K00374", "K02567", "K02568"),
  NO3_NO2_assim = c("K00367", "K00372", "K00362", "K00363", "K00366", "K15578"),
  Denitrification = c("K00368", "K15864", "K04561", "K00376", "K02305"),
  N_fixation = c("K02586", "K02588", "K02591", "K00531"),
  NH4_assimilation = c("K01915", "K00261", "K00266"),
  DNRA = c("K03385", "K15876")
)
ko_to_module <- setNames(rep(names(modules), lengths(modules)),
                         unlist(modules, use.names = FALSE))

# 7. Functional heatmap --------------------------------------------------------
# Optionally average biological samples within each site FOR VISUALIZATION.
# Unlike the original site-name parsing, this requires an explicit site ID.
if ("site" %in% names(meta_sample)) {
  abund_plot <- collapse_by_group(abund_sample, meta_sample$site)
  meta_plot <- collapse_metadata(meta_sample, meta_sample$site, c("region", "land"))
} else {
  abund_plot <- abund_sample
  meta_plot <- meta_sample
}
meta_plot <- meta_plot[colnames(abund_plot), , drop = FALSE]
stopifnot(identical(colnames(abund_plot), meta_plot$sample))

selected_kos <- head(kw_results$KO, max_genes)
if (length(selected_kos) == 0L) stop("No KOs available for the heatmap.")

hm <- abund_plot[selected_kos, , drop = FALSE]
# Row-wise z-scores highlight relative patterns for each individual KO.
z <- t(scale(t(hm)))
z[!is.finite(z)] <- 0  # Constant rows have no relative variation.

gene_labels <- unname(gene_map[rownames(z)])
labels <- ifelse(is.na(gene_labels) | !nzchar(gene_labels), rownames(z),
                 paste(rownames(z), gene_labels, sep = " - "))
row_module <- unname(ko_to_module[rownames(z)])
row_module[is.na(row_module)] <- "Unassigned"

row_annotation <- data.frame(
  Module = factor(row_module, levels = c(names(modules), "Unassigned")),
  row.names = rownames(z)
)
column_annotation <- data.frame(
  Region = as.character(meta_plot$region),
  Land_use = as.character(meta_plot$land),
  row.names = meta_plot$sample
)

row_order <- order(row_annotation$Module)
column_order <- order(meta_plot$region, meta_plot$land, meta_plot$sample)
z <- z[row_order, column_order, drop = FALSE]
row_annotation <- row_annotation[rownames(z), , drop = FALSE]
column_annotation <- column_annotation[colnames(z), , drop = FALSE]
row_gaps <- cumsum(rle(as.character(row_annotation$Module))$lengths)
row_gaps <- row_gaps[row_gaps < nrow(z)]

ko_labels <- setNames(labels, selected_kos)
pheatmap(
  z, cluster_rows = FALSE, cluster_cols = FALSE,
  annotation_row = row_annotation, annotation_col = column_annotation,
  labels_row = unname(ko_labels[rownames(z)]),
  gaps_row = row_gaps,
  border_color = NA,
  main = paste("Predicted nitrogen-cycling KOs | ranked by", group_field),
  filename = file.path(output_dir, "nitrogen_ko_heatmap.pdf"),
  width = 12, height = 10
)

# 8. Differential abundance with LinDA ----------------------------------------
# LinDA with FDR adjustment is the approach reported in the article.
# Unlike the original exploratory script, use the same grouping field and
# biological-sample-level profiles as the Kruskal-Wallis analysis.
# LinDA is run on the supplied nitrogen KO subset, as in the original script.
# This is illustrative; the testing universe and model design must be verified
# before interpreting the results as those of the publication.
linda_results <- ggpicrust2::pathway_daa(
  abundance = as.data.frame(abund_sample, check.names = FALSE),
  metadata = meta_sample,
  group = group_field,
  reference = NULL,
  daa_method = "LinDA",
  select = NULL,
  p.adjust = "fdr"
)

write.csv(linda_results, file.path(output_dir, paste0("linda_", group_field, ".csv")),
          row.names = FALSE)

capture.output(sessionInfo(), file = file.path(output_dir, "session_info.txt"))
