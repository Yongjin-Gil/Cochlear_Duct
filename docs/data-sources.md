# Data sources

"Confirmed" means checked against the paper, the original code and the source
repository during the code review of December 2026.

| Dataset | Original publication | Species | Stages | Data type | Accession | Role in this study | Source |
|---|---|---|---|---|---|---|---|
| Mouse Organogenesis Cell Atlas, auditory epithelial trajectory | Cao et al., 2019, *Nature* 566:496-502 | Mouse | E9.5-E13.5 | sci-RNA-seq3, Monocle CDS object | None cited in the paper; the atlas is deposited as [GSE119945](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE119945) | Auditory epithelial cells across five stages | [Download page cited in the paper](https://oncoscape.v3.sttrcancer.org/atlas.gs.washington.edu.mouse.rna/downloads) |
| Otic lineage of Foxg1-Cre; Ai9 embryos | Sun et al., 2022, *Cell Reports* 38:110542 | Mouse | E9.5, E11.5, E13.5 | 10x scRNA-seq count matrices, 8 samples | [GSE178931](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178931) | Main source of inner-ear cells | GEO supplementary file `GSE178931_RAW.tar` |
| ClinGen hearing-loss gene curation | DiStefano et al., 2020, *Medizinische Genetik* 32:109-115 | Human | Not applicable | Gene-disease table | None | Overlap with co-expression modules | [doi:10.1515/medgen-2020-2018](https://doi.org/10.1515/medgen-2020-2018) |

The immunofluorescence images were produced for the paper (ICR mice,
E9.5-E13.5). Neither the images nor their quantification are in this repository.

## Cell numbers checked against the source

The eight GSE178931 matrices were read in full and the published filter
(`nCount_RNA > 800`, `nFeature_RNA > 200`, mitochondrial share `< 10%`) was
applied.

| Sample | Stage | Cells | Cells passing the filter |
|---|---|---:|---:|
| GSM5401072 | E9.5 | 24,344 | 19,233 |
| GSM5401073 | E11.5 | 8,320 | 8,232 |
| GSM5401074 | E11.5 | 8,553 | 8,468 |
| GSM5401075 | E11.5 | 9,142 | 9,058 |
| GSM5401076 | E13.5 | 8,218 | 8,115 |
| GSM5401077 | E13.5 | 8,568 | 8,469 |
| GSM5401078 | E13.5 | 7,952 | 7,844 |
| GSM5401079 | E13.5 | 9,302 | 9,160 |
| **Total** | | **84,399** | **78,579** |

- The paper gives 5,000 cells for the Cao et al. trajectory. 84,399 + 5,000 =
  89,399, exactly the number of cells the paper reports before filtering.
- The paper reports 81,102 cells after filtering. This implies that 2,523 of the
  5,000 Cao et al. cells passed. That number is inferred; the Cao et al. object
  was not opened.
- Four extremes in Methods 4.4 come from these matrices: 141,411 maximum counts,
  35 and 9,885 genes, and 97.14% maximum mitochondrial share. The
  reported minimum of 366 counts is below the Sun et al. minimum of 500, so it
  must come from the Cao et al. cells.

## ClinGen table

- The file has 173 gene-disease rows for 148 genes: 86 Definitive, 12 Strong
  (one spelled `STRONG`), 25 Moderate, 35 Limited, 10 Disputed and 5 Refuted.
- The original README and the paper cite DiStefano et al. (2020). The date on
  which the table was obtained, and whether it came from the article or from the
  ClinGen website, is not recorded. **The authors need to confirm this.**
- ClinGen updates its classifications. The tracked file is the version used for
  the paper and should not be replaced.
