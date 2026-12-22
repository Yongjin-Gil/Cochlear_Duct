# Molecular Characterization of Subdomain Specification of the Cochlear Duct Based on *Foxg1* and *Gata3*

Analysis code for a single-cell transcriptomic study of the developing mouse
cochlear duct.

## Publication

**Molecular Characterization of Subdomain Specification of Cochlear Duct Based
on Foxg1 and Gata3**

Yongjin Gil†, Jiho Ryu†, Hayoung Yang†, Yechan Ma, Ki-Hoan Nam, Sung-Wuk Jang\*,
Sungbo Shim\*

† Equal contribution (co-first authors). \* Corresponding authors.

*International Journal of Molecular Sciences*, 2024, 25(23), 12700 ·
[doi:10.3390/ijms252312700](https://doi.org/10.3390/ijms252312700) ·
[Full text](https://www.mdpi.com/1422-0067/25/23/12700)

## Research Overview

The cochlear duct forms from the otic vesicle and is divided early into a roof
and a floor. The floor contains the greater epithelial ridge (GER), the
prosensory domain (PSD) and the lesser epithelial ridge (LER). *Gata3* is an
established regulator of inner-ear development. *Foxg1* is also required, but its
detailed expression in the early cochlear duct had not been described.

This study asked where *Foxg1* and *Gata3* are expressed as the duct becomes
patterned, and which genes share their expression. Immunofluorescence from E9.5
to E13.5 was combined with a reanalysis of two public single-cell RNA-seq
datasets. The computational part integrates 81,102 cells, isolates 2,095 E13.5
cochlear epithelial cells, and builds a co-expression network with hdWGCNA.

The resulting modules link expression domains to gene programs and provide a map
on which known hearing-loss genes can be placed.

## Graphical Abstract

<img src="assets/images/Foxg1_Summary2.png" width="850" alt="Schematic summary: cochlear duct domains, FOXG1 and GATA3 expression from E9.5 to E13.5, gene modules, gene networks and hearing-loss genes">

*Schematic summary of the study.*

## Research Questions

1. How do the FOXG1 and GATA3 expression domains change between E9.5 and E13.5?
2. Which cell types are present in integrated single-cell data of the developing
   inner ear, and which of them form the cochlear epithelium?
3. Which co-expression modules describe the E13.5 cochlear epithelium, and which
   duct regions do they correspond to?
4. Which genes are co-expressed with *Foxg1* and with *Gata3*?
5. In which modules are known hearing-loss genes found?

## Data Sources

| Dataset | Original publication | Species | Developmental stage | Data type | Accession | Role in this study | Source URL |
|---|---|---|---|---|---|---|---|
| Mouse Organogenesis Cell Atlas, auditory epithelial trajectory | Cao et al. (2019) | Mouse | E9.5-E13.5 | sci-RNA-seq3 | Not cited in the paper; atlas: GSE119945 | Auditory epithelial cells from five stages | [Atlas downloads](https://oncoscape.v3.sttrcancer.org/atlas.gs.washington.edu.mouse.rna/downloads) |
| Otic lineage of Foxg1-Cre; Ai9 embryos | Sun et al. (2022) | Mouse | E9.5, E11.5, E13.5 | 10x scRNA-seq | GSE178931 | Main source of inner-ear cells | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178931) |
| ClinGen hearing-loss gene curation | DiStefano et al. (2020) | Human | Not applicable | Gene-disease table | None | Overlap with modules | [Article](https://doi.org/10.1515/medgen-2020-2018) |

Details and cell numbers per sample: [docs/data-sources.md](docs/data-sources.md).

## Analysis Workflow

<img src="assets/images/Foxg1_Pipeline2.png" width="750" alt="Workflow from data download through quality control, normalization, integration, annotation and subsetting to network, ontology and hearing-loss analyses">

*Workflow of the published analysis (Figure S8 of the paper).*

| Step | Script | Method |
|---|---|---|
| 1 | [01_seurat_pipeline.R](scripts/01_seurat_pipeline.R) | Quality control, SCTransform, Harmony integration, clustering, marker genes, cell-type annotation |
| 2 | [02_subset_clustering.R](scripts/02_subset_clustering.R) | Selection and re-clustering of E13.5 otic epithelial cells |
| 3 | [03_hdwgcna.R](scripts/03_hdwgcna.R) | Metacells, signed co-expression network, module eigengenes, hub genes |
| 4 | [04_foxg1_gata3_network.R](scripts/04_foxg1_gata3_network.R) | Pearson correlation with *Foxg1* and *Gata3*, gene networks |
| 5 | [05_gene_ontology.R](scripts/05_gene_ontology.R) | GO Biological Process enrichment |
| 6 | [06_disease_association.R](scripts/06_disease_association.R) | Overlap of ClinGen hearing-loss genes with modules |
| 7 | [07_visualization.R](scripts/07_visualization.R) | UMAPs, marker dot plot, feature plots |

## Key Findings

**Reported results**

- FOXG1 and GATA3 are both present throughout the otic vesicle at E9.5. By E13.5,
  GATA3 is confined to the floor of the duct. FOXG1 remains widespread in the
  apical duct but is reduced in the floor of the basal duct.
- Eight inner-ear cell types were annotated, including otic epithelial cells.
- Ten co-expression modules were found in E13.5 cochlear epithelial cells. Known
  marker genes relate them to the roof (M1), LER and PSD (M2), GER and PSD (M3),
  and GER and roof (M6). Others reflect processes such as the cell cycle (M4).
- *Foxg1* belongs to module M6, and its strongest partners are in M3 and M6.
  *Gata3* and its partners are in M2.
- 35 ClinGen hearing-loss genes are members of the modules. No syndrome was
  specific to one module.

**Interpretation by the authors**

- FOXG1 becomes restricted to the GER as the duct matures from base to apex, and
  is unlikely to determine cell fate at this stage.
- Genes that share a module or network may share functions.

Co-expression does not show that one gene regulates another. Membership of a
hearing-loss gene in a module does not show that the module causes disease.

## Representative Figures

Figures are from the paper (© 2024 the authors, licensee MDPI,
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)) and were reduced in
size. They were not regenerated with the code in this repository.

### Cell types of the developing inner ear (Figure 2)

<img src="assets/images/ijms-25-12700-figure2.png" width="800" alt="Figure 2: UMAPs by cell type, dataset and stage, marker expression, and marker dot plot">

- **Biological question:** Which cell types are present, and which cells form the cochlear epithelium?
- **Analytical approach:** SCTransform normalization, Harmony integration of two datasets, graph-based clustering, marker genes.
- **Main observation:** Eight clusters; cluster C2 expresses *Epcam* and other epithelial genes.
- **Interpretation:** C2 represents otic epithelial cells and was used for all later steps.
- **Corresponding scripts:** [01](scripts/01_seurat_pipeline.R), [07](scripts/07_visualization.R)

### Co-expression modules at E13.5 (Figure 3)

<img src="assets/images/ijms-25-12700-figure3.png" width="800" alt="Figure 3: ten co-expression modules with hub genes, radar chart of module connectivity, and hub gene network">

- **Biological question:** Can gene programs separate duct regions that clustering does not resolve?
- **Analytical approach:** hdWGCNA on metacells with a signed network; genes ranked by module connectivity (kME).
- **Main observation:** Ten modules. *Otx2* connects most strongly to M1, *Gata3* to M2, *Sox2* and *Fgf10* to M3.
- **Interpretation:** Several modules correspond to the roof, LER, PSD and GER.
- **Corresponding script:** [03](scripts/03_hdwgcna.R)

### *Foxg1* and *Gata3* networks (Figure 4)

<img src="assets/images/ijms-25-12700-figure4.png" width="700" alt="Figure 4: expression of Foxg1 and Gata3, their co-expression networks, and enriched GO terms">

- **Biological question:** Which genes share the expression pattern of *Foxg1* or *Gata3*?
- **Analytical approach:** Pearson correlation in E13.5 epithelial cells, module filter, top 20 partners, GO enrichment.
- **Main observation:** The two genes occupy largely separate areas of the UMAP. *Foxg1* partners include *Tecta*, *Fgf10* and *Six2*; *Gata3* partners include *Isl1*, *Fst* and *Clu*.
- **Interpretation:** The genes mark different epithelial programs. Edges show correlation, not regulation.
- **Corresponding scripts:** [04](scripts/04_foxg1_gata3_network.R), [05](scripts/05_gene_ontology.R), [07](scripts/07_visualization.R)

### Hearing-loss genes in modules (Figure 6)

<img src="assets/images/ijms-25-12700-figure6.png" width="750" alt="Figure 6: hearing-loss genes and associated diseases by module, module connectivity, and summary drawing">

- **Biological question:** In which expression programs do known hearing-loss genes occur?
- **Analytical approach:** Overlap of ClinGen genes with module members; Z-scored kME values.
- **Main observation:** 35 genes fall into eight modules; M8 and M10 contain none.
- **Interpretation:** The map suggests where these genes act during development. No enrichment test was performed.
- **Corresponding script:** [06](scripts/06_disease_association.R)

All panels: [docs/paper-code-mapping.md](docs/paper-code-mapping.md).

## Repository Structure

```text
Cochlear_Duct/
├── original/          Scripts published with the paper, unchanged
├── scripts/           Refactored analysis, steps 00 to 07
├── R/                 Shared functions
├── config/            Parameters of the published analysis
├── data/              ClinGen table; instructions for the public datasets
├── results/, figures/ Output folders (contents not tracked)
├── assets/images/     Images used in this README
├── tests/             Unit tests and a small end-to-end test
├── docs/              Code audit, figure mapping, data sources, reproducibility
└── run_analysis.R     Runs the steps in order
```

`original/` is the record of the publication. `scripts/` applies the same methods
and parameters and corrects errors that stopped the original code; see the
[code audit](docs/code-audit.md).

## Reproducibility

**Status: the published figures have not been regenerated.** The refactored
workflow ran from start to finish on a small test dataset, and steps 1-6 gave the
same results as the original code. The full run needs a 13.2 GB download, and the
processed objects behind the paper are not public.

**Requirements.** R 4.4 and the packages below. The largest count matrix has
31,054 genes and 24,344 cells; the memory needed for the full run was not
measured.

**Installation**

```bash
git clone https://github.com/Yongjin-Gil/Cochlear_Duct.git
cd Cochlear_Duct
```

Then restore the tested packages in R:

```r
install.packages("renv")
renv::restore(library = .libPaths()[1])
```

**Data preparation.** Place the public datasets as described in
[data/README.md](data/README.md), then check them:

```bash
Rscript run_analysis.R --check
```

**Execution**

```bash
Rscript run_analysis.R            # all unfinished steps, in order
Rscript run_analysis.R --from=3   # repeat steps 3 to 7
Rscript run_analysis.R --only=5   # repeat step 5
```

**Expected outputs.** Tables and Seurat objects in [results/](results/README.md),
PDF figures in [figures/](figures/README.md).

**Intermediate files.** Every step saves its result, so an interrupted run
continues with the first unfinished step.

**Tests**

```bash
Rscript tests/testthat.R
```

**Known limitations.** Clusters and modules are selected by number. If a rerun
gives a different number of clusters or modules, the scripts stop and ask for a
review. What was tested, and what was not, is listed in
[docs/reproducibility.md](docs/reproducibility.md).

## Software Environment

| Package | Paper | Original README | Tested in 2026 |
|---|---|---|---|
| R | 4.4.1 | 4.4.1 | 4.4.1 |
| Seurat | 5.1.0 | 5.1.0 | 5.1.0 |
| hdWGCNA | 0.3.03 | 0.3.02 | 0.3.03 |
| clusterProfiler | 4.12.0 | 4.13.4 | 4.12.6 |
| org.Mm.eg.db | 3.19.1 | 3.20.0 | 3.19.1 |
| igraph | 2.0.3 | 2.0.3 | 2.1.1 |
| ggplot2 | 3.5.1 | 3.5.1 | 3.5.1 |
| fmsb | 0.7.6 | Not listed | 0.7.6 |

[`renv.lock`](renv.lock) records the tested environment, not the one used for the
paper.

## Author Contributions

According to the paper, Yongjin Gil contributed to:

| Role (paper) | Shared with |
|---|---|
| Software | Sole contributor |
| Methodology | H. Yang |
| Validation | J. Ryu, Y. Ma |
| Formal analysis, data curation, visualization, original draft | J. Ryu, H. Yang |
| Investigation | J. Ryu |

In this repository, this covers the collection of public single-cell data,
preprocessing, integration, network analysis, and figures (scripts 1-7).

Other roles: conceptualization, supervision, project administration, and review
and editing, S. Shim and S.-W. Jang; resources, K.-H. Nam and S.-W. Jang; funding
acquisition, S. Shim, S.-W. Jang and K.-H. Nam.

## Limitations

- The networks are based on correlation and give no direction or mechanism.
- Cells were treated as independent observations, so p-values are best read as a
  ranking.
- Most cells come from one dataset (84,399 of 89,399 before filtering).
- Human gene symbols were matched to mouse genes by letter case, which misses
  some orthologues.
- The hearing-loss analysis is an overlap and includes genes with limited or
  disputed evidence.
- The selection of otic subclusters in the code is not described in the paper.

Details: [docs/analysis-notes.md](docs/analysis-notes.md).

## Citation

Gil, Y., Ryu, J., Yang, H., Ma, Y., Nam, K.-H., Jang, S.-W., & Shim, S. (2024).
Molecular characterization of subdomain specification of cochlear duct based on
Foxg1 and Gata3. *International Journal of Molecular Sciences*, *25*(23),
Article 12700. https://doi.org/10.3390/ijms252312700

Machine-readable metadata: [CITATION.cff](CITATION.cff).

## References

- Cao, J., Spielmann, M., Qiu, X., Huang, X., Ibrahim, D. M., Hill, A. J., et al.
  (2019). The single-cell transcriptional landscape of mammalian organogenesis.
  *Nature*, *566*, 496-502. https://doi.org/10.1038/s41586-019-0969-x
- DiStefano, M. T., Hughes, M. Y., Patel, M. J., Wilcox, E. H., & Oza, A. M.
  (2020). Expert interpretation of genes and variants in hereditary hearing loss.
  *Medizinische Genetik*, *32*, 109-115. https://doi.org/10.1515/medgen-2020-2018
- Korsunsky, I., Millard, N., Fan, J., Slowikowski, K., Zhang, F., Wei, K., et al.
  (2019). Fast, sensitive and accurate integration of single-cell data with
  Harmony. *Nature Methods*, *16*, 1289-1296.
  https://doi.org/10.1038/s41592-019-0619-0
- Morabito, S., Reese, F., Rahimzadeh, N., Miyoshi, E., & Swarup, V. (2023).
  hdWGCNA identifies co-expression networks in high-dimensional transcriptomics
  data. *Cell Reports Methods*, *3*, 100498.
  https://doi.org/10.1016/j.crmeth.2023.100498
- Sun, Y., Wang, L., Zhu, T., Wu, B., Wang, G., Luo, Z., Li, C., Wei, W., &
  Liu, Z. (2022). Single-cell transcriptomic landscapes of the otic neuronal
  lineage at multiple early embryonic ages. *Cell Reports*, *38*, 110542.
  https://doi.org/10.1016/j.celrep.2022.110542

## License and Data Usage

No license has been chosen for the code yet; until then, please contact the
authors before reusing it. The article and its figures are published under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The public datasets
remain subject to the terms of their providers; please cite the original
publications.
