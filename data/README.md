# Data

Only the ClinGen gene table is tracked. The single-cell data are public but too
large for Git; download them into the layout below. Provenance is documented in
[docs/data-sources.md](../docs/data-sources.md).

```text
data/
├── Hearing_Loss_Genes_Clingen.csv
└── raw/                                  (ignored by Git)
    ├── cao_2019/
    │   └── Auditory_epithelial_trajectory_cds.RDS
    └── sun_2022/
        ├── GSM5401072_E9_5_raw_count.csv.gz
        ├── GSM5401073_E11_5_1_raw_count.csv.gz
        ├── GSM5401074_E11_5_2_raw_count.csv.gz
        ├── GSM5401075_E11_5_3_raw_count.csv.gz
        ├── GSM5401076_E13_5_1_raw_count.csv.gz
        ├── GSM5401077_E13_5_2_raw_count.csv.gz
        ├── GSM5401078_E13_5_3_raw_count.csv.gz
        └── GSM5401079_E13_5_4_raw_count.csv.gz
```

**Sun et al. (2022).** Download `GSE178931_RAW.tar` (253 MB) from
[GEO GSE178931](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178931)
and extract it:

```bash
mkdir -p data/raw/sun_2022
tar -xf GSE178931_RAW.tar -C data/raw/sun_2022
```

**Cao et al. (2019).** The paper cites the
[Mouse RNA Atlas download page](https://oncoscape.v3.sttrcancer.org/atlas.gs.washington.edu.mouse.rna/downloads).
That page offers `sub_trajectory_summary.tar.gz` (13.2 GB). The original script
read `Auditory_epithelial_trajectory_cds.RDS` from a folder of the same name.
The archive was not downloaded during the 2026 code review, so its internal
layout is unconfirmed.

Check that everything is in place with `Rscript run_analysis.R --check`.

## Hearing_Loss_Genes_Clingen.csv

173 gene-disease rows covering 148 human genes, plus 10 empty rows at the end.

| Column | Content |
|---|---|
| `Gene` | Human gene symbol |
| `Curated Disease Association` | Disease name |
| `Inheritance` | Mode of inheritance |
| `Classification` | ClinGen evidence level, from Definitive to Refuted |
