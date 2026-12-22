# Analysis notes: limitations and possible extensions

Sections 1-6 describe the published analysis, which the scripts keep unchanged.
Section 7 lists ideas that have **not** been carried out.

## 1. Cluster and module numbers are not stable identifiers

Cell types, the otic subset and the network modules are all selected by number
(cluster 2, subclusters 2 and 3, modules CD-M2, CD-M3 and CD-M6). Clustering and
module detection can number groups differently after a change in package version
or random state. The scripts stop when the number of clusters or modules
changes. They cannot detect two groups that swapped numbers, so markers must be
checked before the results are interpreted.

## 2. Correlation analysis

- Pearson correlation is computed on SCT-corrected counts. These are discrete
  and contain many zeros, so the normality assumption behind the p-values does
  not hold.
- Cells are treated as independent although they come from a few samples. The
  p-values are therefore too small and best read as a ranking.
- Genes without variance have no defined correlation. They are reported as `NA`
  and do not count towards the Bonferroni correction, as in the original.
- The networks are star-shaped: every edge joins Foxg1 or Gata3 to one partner.
  Edges show co-expression, not regulation, and have no direction.

## 3. Gene Ontology

- No background set is given, so enrichment is measured against all mouse genes
  with a BP annotation. The modules were built from at most 3,000 variable genes,
  which can inflate the significance of tissue-specific terms.
- In the dot plots, light grey marks the smallest adjusted p-value and full
  colour the largest one shown. This is the published colour scale, but it is the
  reverse of the common convention.

## 4. Human to mouse gene symbols

The original converts symbols by changing case (`GATA3` to `Gata3`). Against the
MGI homology table (downloaded December 2026), 137 of the 148 ClinGen genes have
exactly one mouse orthologue with the converted symbol. The other 11:

| ClinGen symbol | Converted | Situation |
|---|---|---|
| DCDC2 | Dcdc2 | Mouse symbol is Dcdc2a |
| KITLG | Kitlg | Mouse symbol is Kitl |
| TIMM8A | Timm8a | Mouse symbol is Timm8a1 |
| LRTOMT | Lrtomt | Mouse genes are Tomt and Lrrc51 |
| SERPINB6 | Serpinb6 | Five mouse paralogues, Serpinb6a to Serpinb6e |
| KIAA1199 | Kiaa1199 | Outdated symbol, not in the MGI table |
| MT-RNR1, MT-TS1 | Mt-rnr1, Mt-ts1 | Mitochondrial genes, not in the MGI table |
| HARS, KARS | Hars, Kars | Older symbols, but present in the count matrices |
| PRPS1 | Prps1 | Converted symbol is correct; MGI lists a second orthologue |

The first eight converted symbols (DCDC2 to MT-TS1) do not occur in the Sun et
al. matrices, so these genes could not be found in any module. Whether a correct
mapping would add genes to the 35 in the paper is unknown without the module
table.

## 5. ClinGen evidence levels

The overlap uses all rows, including Disputed and Refuted ones. Among the 35
published genes, *Tmtc2* (CD-M5) is listed only as Disputed for NSHL. Six genes
have no classification above Limited: *Col9a2*, *Ror1*, *Ccdc50*, *Snai2* and
*Crym*, together with *Tmtc2*. Script 06 writes the classification next to each
gene so that readers can judge the evidence.

## 6. Gene overlap is not enrichment

The paper and the original script use the word "enrichment" for the hearing-loss
analysis. The code finds which ClinGen genes are in which module. It does not
test whether a module holds more of them than expected by chance.

## 7. Possible extensions (not performed)

- Identify clusters and modules by marker genes instead of by number.
- Use an orthologue table for the human to mouse conversion.
- Repeat GO enrichment with the network input genes as the background.
- Test module overlap with a hypergeometric test and multiple-testing correction.
- Restrict the ClinGen table to Definitive, Strong and Moderate genes.
- Check the co-expression networks with replicate-aware or metacell correlation.
