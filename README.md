# 16S rRNA Microbiome Analysis in R

![R](https://img.shields.io/badge/R-276DC3?style=flat-square&logo=r&logoColor=white)
![QIIME 2](https://img.shields.io/badge/QIIME%202-008C95?style=flat-square)
![microeco](https://img.shields.io/badge/microeco-426B9E?style=flat-square)
![PICRUSt2](https://img.shields.io/badge/PICRUSt2-38845C?style=flat-square)
![KEGG](https://img.shields.io/badge/KEGG-7952B3?style=flat-square)
![ggplot2](https://img.shields.io/badge/ggplot2-E76F51?style=flat-square)

## Overview

R scripts for downstream analysis of 16S rRNA amplicon sequencing data, combining bacterial taxonomic profiling, diversity analysis and microbial functional inference. This project is based on a peer-reviewed study investigating how biogeoclimatic regions and land use shape bacterial communities and predicted nitrogen-cycling potential in headwater stream sediments.

The study covered 12 streams across three biogeoclimatic regions of the Iberian Peninsula and four land-use categories. This repository illustrates selected analytical approaches developed during the research.

## Analysis workflow

```mermaid
flowchart TD
    A["16S rRNA amplicon sequencing"] --> B["Sequence processing: QIIME 2 / DADA2"]
    B --> C["ASV table and taxonomy"]
    B --> D["PICRUSt2: predicted KO abundances"]
    C --> E["01 — Taxonomic analysis in R"]
    D --> F["02 — Functional analysis in R"]
    E --> G["Diversity, composition and shared ASVs"]
    F --> H["Differential abundance and nitrogen-cycle profiles"]
    G --> I["Statistical tables and visualizations"]
    H --> I
```

The two R scripts cover the downstream analysis stages, not the upstream sequence processing or PICRUSt2 prediction.

## Repository contents

| Script | Analysis |
| --- | --- |
| [01_taxonomic_analysis.R](01_taxonomic_analysis.R) | QIIME 2 artifact import, taxonomic composition, relative abundance, alpha diversity, ANOVA, Tukey HSD, shared and exclusive ASVs, and family-level heatmaps. |
| [02_functional_analysis.R](02_functional_analysis.R) | Predicted KEGG Ortholog (KO) abundance processing, metadata alignment, technical replicate aggregation, LinDA and exploratory Kruskal–Wallis tests with FDR correction, nitrogen-cycle functional annotations, and standardized heatmaps. |

## Technical skills

- **Bioinformatics:** 16S rRNA microbiome analysis, ASV tables, taxonomic profiling, functional prediction outputs and KEGG annotations.
- **Programming and data handling:** R, custom functions, data cleaning, manipulation of abundance matrices, integration of metadata and sample-ID validation.
- **Biostatistics:** alpha diversity (Shannon, Simpson, Chao1, ACE and observed richness), ANOVA, Tukey HSD, differential abundance and multiple-testing correction.
- **Visualization:** relative abundance plots, boxplots, Venn diagrams and annotated heatmaps.

## Requirements

The original publication used R 4.4, microeco 1.8.0, PICRUSt2 2.6.3 and ggpicrust2 2.5.2. A complete version-locked environment has not been reconstructed.

| Script | R packages |
| --- | --- |
| Taxonomic analysis | microeco, file2meco, dplyr, tidyr, tibble, vegan, ggplot2, broom, multcompView, pheatmap, RColorBrewer |
| Functional analysis | readxl, dplyr, stringr, stringi, pheatmap, RColorBrewer, ggpicrust2, MicrobiomeStat |

QIIME 2 artifact import may also require Bioconductor dependencies such as rhdf5 and Biostrings.

## Data and usage

Raw sequencing data from the published study are associated with NCBI BioProject [PRJNA1457075](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1457075). The processed input files required by these scripts are not included in this repository.

If using the scripts with compatible data, install the required packages and place the following inputs in a local `data/` directory:

| File | Expected content |
| --- | --- |
| `feature-table.qza` | Preprocessed integer ASV counts, one column per biological sample |
| `taxonomy.qza` | Taxonomic assignments |
| `rooted-tree.qza` | Rooted phylogenetic tree |
| `representative-sequences.qza` | Representative ASV sequences |
| `metadata.csv` | Semicolon-delimited metadata, first column sample ID; fields: name, region, land |
| `picrust2_nitrogen_kos.xlsx` | Predicted nitrogen-related KO abundance matrix; KOs in rows and samples in columns |
| `nitrogen_ko_annotations.xlsx` | KO IDs and gene descriptions |
| `picrust2_metadata.csv` | Semicolon-delimited metadata; fields: sample_name, name, region, land; optional site |

From the repository root, the intended commands are:

```bash
Rscript 01_taxonomic_analysis.R
Rscript 02_functional_analysis.R
```

The scripts are designed to write statistical tables, figures and R session information to `results/` (functional outputs under `results/functional/`). See the script headers for detailed input requirements and assumptions.

## Scope and reproducibility

These are curated, simplified versions of the original research scripts, prepared as a professional portfolio. They have been reviewed statically but have not been executed against the original data. They are **not a complete, validated reproduction of the published study**.

The original filtering, rarefaction, replicate handling and other analytical decisions are not fully reconstructed. PCoA, PERMANOVA and LEfSe are not implemented here. The functional script explicitly averages technical replicates before inference and retains separate LinDA and exploratory Kruskal–Wallis analyses; the latter is used to rank KOs for the heatmap, not to imply that all selected KOs are significant. The incomplete exploratory environmental-correlation block is not included.

PICRUSt2 outputs represent predicted functional potential, not direct measurements of gene abundance, expression or process rates. The study's limited independent stream-level replication also warrants caution when interpreting land-use comparisons.

## Associated publication

Cabello-Alemán, L., Carpena-Istán, V., Fenoy, E., Pérez, J., Hernández-Maqueda, R., Boyero, L., Casas, J. J., & López, M. J. (2026). Biogeoclimatic Regions and Land-Use Structure Bacterial Biodiversity and Inferred Nitrogen-Cycling Potential in Headwater Stream Sediments. *Microbial Ecology*, 89, 219.

**DOI:** [10.1007/s00248-026-02875-3](https://doi.org/10.1007/s00248-026-02875-3)


## Authors and contributions

**Repository maintainer:** Lucía Cabello-Alemán

**Original research and data analysis:** Lucía Cabello-Alemán
and Víctor Carpena-Istán, in collaboration with the research team.

**Research co-authors:**

- Víctor Carpena-Istán
- Encarnación Fenoy
- Javier Pérez
- Rafael Hernández-Maqueda
- Luz Boyero
- José Jesús Casas
- María José López

This repository contains curated and simplified versions
of the original R scripts, prepared and maintained by
Lucía Cabello-Alemán.

Please cite the associated publication when referring
to the original research.


[![ORCID](https://img.shields.io/badge/ORCID-A6CE39?style=flat-square&logo=orcid&logoColor=white)](https://orcid.org/0000-0001-7304-4491)
