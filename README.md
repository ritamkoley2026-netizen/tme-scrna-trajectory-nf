# tme-scrna-trajectory-nf

**Single-cell tumor microenvironment integration, CD8+ T-cell pseudotime, and differential cell–cell communication in basal cell carcinoma treated with anti-PD-1 (GSE123813)**

![Nextflow](https://img.shields.io/badge/Nextflow-26.10.7-23AA62?logo=nextflow&logoColor=white)
![Python](https://img.shields.io/badge/Python-3.12-3776AB?logo=python&logoColor=white)
![Scanpy](https://img.shields.io/badge/Scanpy-1.11.5-orange)
![Harmony](https://img.shields.io/badge/Batch%20correction-Harmony-purple)
![Palantir](https://img.shields.io/badge/Trajectory-Palantir-teal)
![LIANA+](https://img.shields.io/badge/Cell--cell%20communication-LIANA%2B-crimson)
![Platform](https://img.shields.io/badge/platform-macOS%20ARM64-lightgrey)
![Data](https://img.shields.io/badge/NCBI%20GEO-GSE123813-blue)

## Table of Contents

1. [Title, Badges and Abstract](#1-title-badges-and-abstract)
2. [Dataset and Clinical Cohort Stratification](#2-dataset-and-clinical-cohort-stratification)
3. [Work Procedure and Pipeline Architecture](#3-work-procedure-and-pipeline-architecture)
4. [Quantitative Results and Biological Interpretation](#4-quantitative-results-and-biological-interpretation)
5. [Repository Structure](#5-repository-structure)
6. [Installation and Reproduction Guide](#6-installation-and-reproduction-guide)
7. [Methodological Limitations and Future Directions](#7-methodological-limitations-and-future-directions)
8. [References](#8-references)

---

## 1. Title, Badges and Abstract

### Abstract

Resistance to anti-PD-1 checkpoint blockade is shaped by the composition and transcriptional state of the tumor microenvironment (TME), which bulk profiling cannot resolve. `tme-scrna-trajectory-nf` is a three-stage Nextflow (DSL2) workflow that reanalyzes the single-cell RNA-seq cohort of Yost *et al.* (GSE123813; basal cell carcinoma, paired pre- and post-treatment biopsies from 11 patients). Stage 1 assembles a sparse `AnnData` object, applies QC and Scrublet doublet removal, and integrates donors with Harmony; 53,005 cells (Responder 26,865; Non-Responder 26,140) pass all filters. Stage 2 fits Palantir pseudotime on CD8+ T cells and profiles exhaustion and checkpoint genes. Stage 3 scores ligand–receptor interactions with the LIANA+ consensus resource separately in Responders and Non-Responders and ranks interactions by the difference in specificity rank. The main quantitative findings are: (i) post-treatment Non-Responder biopsies are dominated by `CD8_act_T_cells` (3,808 of 13,651 cells, 27.9%, versus 74 of 12,489, 0.6%, pre-treatment), whereas Responders show `CD8_ex_T_cells` at 2,428 of 18,036 cells (13.5%) and a large `B_cells_1` population post-treatment (5,530 cells, 30.7%, versus 7 cells pre-treatment); (ii) mean CD8+ Palantir pseudotime moves in opposite directions with treatment, from 0.5487 to 0.4122 in Non-Responders and from 0.5905 to 0.6256 in Responders; and (iii) among interactions targeting CD8+ T cells, the largest Non-Responder specificity gains include MHC-II–LAG3 (`HLA-DPB1`→`LAG3`) and `CLEC2D`→`KLRB1` signaling. No statistical tests were run in this repository; all values are descriptive and several carry the sampling caveats listed in [Section 7](#7-methodological-limitations-and-future-directions).

---

## 2. Dataset and Clinical Cohort Stratification

Raw data come from NCBI GEO accession [GSE123813](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE123813) (Yost *et al.*, *Nat Med* 2019):

| File | Content |
| :--- | :--- |
| `GSE123813_bcc_scRNA_counts.txt.gz` | Gene-by-cell UMI count matrix (tab-delimited) |
| `GSE123813_bcc_all_metadata.txt.gz` | Per-cell metadata, including `patient`, `treatment` (`pre`/`post`) and the curated `cluster` label |

The cohort consists of site-matched basal cell carcinoma biopsies collected before (`pre`) and after (`post`) anti-PD-1 therapy. Cells were sorted into three compartments before sequencing: **CD45+ T cells**, **CD45+ non-T immune cells**, and **CD45− tumor/stromal cells**. Because compartments were sorted and recombined, cell-type proportions reported here reflect the sorting design as well as biology (see Section 7).

Patients are assigned to clinical response groups in `bin/01_qc_integrate.py`. Cells from any patient not listed below are removed (`response == "Unknown"`).

| Clinical group | Patient IDs | Timepoints | Role in this analysis |
| :--- | :--- | :--- | :--- |
| **Responders** (n = 6) | `su001`, `su002`, `su003`, `su004`, `su009`, `su012` | `pre`, `post` | Reference group for productive T-cell remodeling |
| **Non-Responders** (n = 5) | `su005`, `su006`, `su007`, `su008`, `su010` | `pre`, `post` | Comparison group for terminal-state and suppressive signaling |

Post-QC cell counts per response and timepoint (from `qc_cell_counts.csv`):

| Response | Treatment | Cells |
| :--- | :--- | ---: |
| Non-Responder | pre | 12,489 |
| Non-Responder | post | 13,651 |
| Responder | pre | 8,829 |
| Responder | post | 18,036 |
| **Total** | | **53,005** |

---

## 3. Work Procedure and Pipeline Architecture

`main.nf` wires three processes. `QC_INTEGRATE` runs first; `TRAJECTORY` and `CELL_COMM` both consume its `integrated.h5ad` and run independently.

```mermaid
flowchart LR
    A[("GSE123813<br/>counts + metadata")] --> B["<b>QC_INTEGRATE</b><br/>modules/qc_integrate.nf<br/>bin/01_qc_integrate.py"]
    B --> C["integrated.h5ad<br/>fig1_tme_umap.png<br/>qc_cell_counts.csv"]
    C --> D["<b>TRAJECTORY</b><br/>modules/trajectory.nf<br/>bin/02_trajectory.py"]
    C --> E["<b>CELL_COMM</b><br/>modules/cell_comm.nf<br/>bin/03_cell_comm.py"]
    D --> F["fig2_cd8_trajectory.png<br/>cd8_pseudotime_summary.csv"]
    E --> G["fig3_liana_signaling.png<br/>differential_lr_network.csv"]
```

Resources are set in `nextflow.config`: local executor (8 CPUs, 14 GB), 4 CPUs and 10 GB per process, `errorStrategy = 'terminate'`, and Conda enabled with `envs/tme_env.yml`.

### Stage 1: QC, normalization, batch integration and annotation (`bin/01_qc_integrate.py`)

1. **Sparse `AnnData` construction.** Read counts and metadata, intersect barcodes, transpose to cells × genes, and store as a `float32` CSR matrix.
2. **Response labeling.** Map `patient` to `Responder` / `Non-Responder` using the table in Section 2; drop unmapped patients.
3. **Cell QC.** Keep cells with `n_genes_by_counts >= 250` and `pct_counts_mt < 15` (mitochondrial genes: prefix `MT-`).
4. **Doublet removal.** `scanpy.pp.scrublet` with `batch_key="patient"`; predicted doublets are removed.
5. **Normalization.** Library-size normalization to 10,000 counts per cell and `log1p`. The normalized object is stored in `adata.raw` for downstream expression queries.
6. **Feature selection and PCA.** 2,500 highly variable genes selected with `batch_key="patient"`; PCA with 30 components on the HVG mask.
7. **Harmony.** `harmonypy.run_harmony` on the PCA embedding with `patient` as the batch variable, stored as `X_pca_harmony`. Harmony converged in 5 iterations.
8. **Graph, UMAP, clustering.** Neighbor graph on `X_pca_harmony` (`n_neighbors=15`), UMAP, and Leiden (resolution 0.6, igraph flavor).
9. **Annotation.** CellTypist (`Immune_All_Low.pkl`, majority voting) is run and written to `obs["celltypist_label"]`. The downstream stages and all figures in this README use the curated `cluster` labels supplied in the GEO metadata, not the CellTypist labels.
10. **Outputs.** `qc_cell_counts.csv` (cells per `response` × `treatment` × `cluster`), `fig1_tme_umap.png`, and `integrated.h5ad`.

### Stage 2: Pseudotime trajectory and exhaustion profiling (`bin/02_trajectory.py`)

1. **Subset.** Cells whose `cluster` label contains "CD8" (`CD8_act_T_cells`, `CD8_ex_T_cells`, `CD8_mem_T_cells`).
2. **Re-embedding.** Neighbor graph (`n_neighbors=15`) and UMAP recomputed on `X_pca_harmony` within the subset.
3. **Diffusion maps.** `palantir.utils.run_diffusion_maps` (10 components) followed by `determine_multiscale_space`.
4. **Root cell.** The cell with the highest raw `TCF7` expression is used as the Palantir start cell.
5. **Palantir.** `run_palantir` with 500 waypoints, yielding `palantir_pseudotime` and `palantir_entropy`.
6. **Gene summary.** Mean log-normalized expression of `TCF7`, `CCR7`, `PDCD1`, `HAVCR2`, `TOX`, `LAG3`, `TIGIT` and mean pseudotime, grouped by `response` × `treatment`.

### Stage 3: Differential cell–cell communication (`bin/03_cell_comm.py`)

1. **Per-group scoring.** For Responders and Non-Responders separately (pre- and post-treatment cells pooled), run `liana.mt.rank_aggregate` on the `cluster` labels with the `consensus` resource, `expr_prop=0.1`, `n_perms=200`, `use_raw=True`.
2. **Comparison.** Inner-join the two result tables on `source`, `target`, `ligand_complex`, `receptor_complex`.
3. **Differential metric.** `specificity_gain_nonresponder = specificity_rank_Responder − specificity_rank_NonResponder`. LIANA ranks are lower for stronger, more specific interactions, so a positive value means the interaction is more specific in Non-Responders.
4. **Outputs.** `differential_lr_network.csv` (50,270 interactions, sorted by the gain) and `fig3_liana_signaling.png` (top 20 interactions whose target cluster name contains "CD8").

---

## 4. Quantitative Results and Biological Interpretation

All numbers below are taken directly from the pipeline output files. Percentages are cells in a cluster divided by total post-QC cells in that response × treatment group, computed from `qc_cell_counts.csv`. A dash (`–`) marks a cluster with no cells in that group (only `B_cells_2` in Non-Responder pre-treatment).

### 4.1 TME Integration and Cellular Composition (`results/01_integration/`)

**Post-QC cell counts per cluster (`qc_cell_counts.csv`)**

| Cluster | NR pre | NR post | R pre | R post |
| :--- | ---: | ---: | ---: | ---: |
| B_cells_1 | 101 | 186 | 7 | 5,530 |
| B_cells_2 | – | 181 | 5 | 8 |
| CAFs | 589 | 307 | 49 | 120 |
| CD4_T_cells | 1,872 | 2,292 | 2,124 | 1,473 |
| CD8_act_T_cells | 74 | 3,808 | 223 | 93 |
| CD8_ex_T_cells | 151 | 116 | 1,040 | 2,428 |
| CD8_mem_T_cells | 2,687 | 1,191 | 3,550 | 4,574 |
| DCs | 161 | 244 | 9 | 55 |
| Endothelial | 190 | 212 | 52 | 17 |
| Macrophages | 1,042 | 1,424 | 117 | 509 |
| Melanocytes | 69 | 69 | 20 | 48 |
| Myofibroblasts | 139 | 185 | 25 | 29 |
| NK_cells | 118 | 316 | 94 | 513 |
| Plasma_cells | 1,692 | 884 | 21 | 47 |
| Tcell_prolif | 140 | 516 | 55 | 146 |
| Tregs | 760 | 819 | 1,349 | 1,610 |
| Tumor_1 | 1,507 | 303 | 28 | 624 |
| Tumor_2 | 1,015 | 51 | 12 | 11 |
| pDCs | 182 | 547 | 49 | 201 |
| **Total** | **12,489** | **13,651** | **8,829** | **18,036** |

NR = Non-Responder, R = Responder.

**Selected cluster fractions (% of cells in the group)**

| Cluster | NR pre | NR post | R pre | R post |
| :--- | ---: | ---: | ---: | ---: |
| CD8_act_T_cells | 0.6 | 27.9 | 2.5 | 0.5 |
| CD8_ex_T_cells | 1.2 | 0.8 | 11.8 | 13.5 |
| CD8_mem_T_cells | 21.5 | 8.7 | 40.2 | 25.4 |
| Tregs | 6.1 | 6.0 | 15.3 | 8.9 |
| B_cells_1 | 0.8 | 1.4 | 0.1 | 30.7 |
| Macrophages | 8.3 | 10.4 | 1.3 | 2.8 |
| Tumor_1 | 12.1 | 2.2 | 0.3 | 3.5 |
| Tumor_2 | 8.1 | 0.4 | 0.1 | 0.1 |

**Interpretation**

* **Non-Responders shift toward `CD8_act_T_cells` after treatment.** The cluster grows from 74 to 3,808 cells (0.6% to 27.9%) while `CD8_mem_T_cells` fall from 2,687 to 1,191 cells (21.5% to 8.7%). In the same group `CD8_ex_T_cells` stay rare (151 pre, 116 post).
* **Responders retain a sizeable `CD8_ex_T_cells` pool.** It comprises 1,040 cells pre-treatment (11.8%) and 2,428 post-treatment (13.5%), about ten-fold the Non-Responder fraction at both timepoints. `CD8_mem_T_cells` remain the largest CD8 cluster in Responders (3,550 pre, 4,574 post).
* **`B_cells_1` expansion is the largest single compositional change.** In Responders the cluster goes from 7 cells to 5,530 (0.1% to 30.7%); in Non-Responders it stays at 101 and 186 cells. This is consistent with B-lineage infiltration accompanying response, but the counts are pooled across patients and cannot show whether one or several patients drive it.
* **Tumor clusters are depleted post-treatment in Non-Responders** (`Tumor_1`: 1,507 to 303; `Tumor_2`: 1,015 to 51). The Responder pre-treatment tumor counts (28 and 12 cells) are too small to treat as a baseline; they reflect how many CD45− cells were sequenced, not necessarily tumor burden.
* **Myeloid and plasma-cell content differs by group.** Non-Responder biopsies contain more `Macrophages` (1,042 and 1,424 cells) and `Plasma_cells` (1,692 and 884) than Responder biopsies (117 and 509; 21 and 47).

![TME Integration UMAP](results/01_integration/fig1_tme_umap.png)

*Figure 1. Harmony-integrated UMAP colored by curated cluster, response group, and treatment timepoint. B-cell clusters, myeloid clusters, and stromal/tumor clusters separate from the T/NK continuum; response and treatment labels are visibly non-uniform across several islands, consistent with the compositional differences above.*

### 4.2 CD8+ T-Cell Exhaustion Trajectory (`results/02_trajectory/`)

**Mean Palantir pseudotime and mean log-normalized expression per group (`cd8_pseudotime_summary.csv`)**

| Response | Treatment | Pseudotime | TCF7 | CCR7 | PDCD1 | HAVCR2 | TOX | LAG3 | TIGIT |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Non-Responder | pre | 0.5487 | 0.2477 | 0.4296 | 0.3531 | 0.0997 | 0.1164 | 0.4745 | 0.7481 |
| Non-Responder | post | 0.4122 | 0.2372 | 0.1919 | 0.3838 | 0.1494 | 0.2174 | 0.9400 | 0.5260 |
| Responder | pre | 0.5905 | 0.3398 | 0.6832 | 0.3104 | 0.1655 | 0.1144 | 0.6315 | 1.0667 |
| Responder | post | 0.6256 | 0.3473 | 0.6024 | 0.3625 | 0.1908 | 0.2065 | 0.8078 | 1.4124 |

Values are rounded to four decimals from the CSV. Pseudotime is scaled 0–1 by Palantir.

**Interpretation**

* **Pseudotime shifts in opposite directions.** Mean pseudotime decreases with treatment in Non-Responders (0.5487 to 0.4122) and increases in Responders (0.5905 to 0.6256). This follows the composition change in Section 4.1: Non-Responder post-treatment CD8 cells are mostly `CD8_act_T_cells`, whereas Responders hold more `CD8_ex_T_cells`.
* **Progenitor markers are higher in Responders.** `TCF7` is 0.3398 and 0.3473 in Responders versus 0.2477 and 0.2372 in Non-Responders. `CCR7` falls with treatment in both groups, from 0.4296 to 0.1919 in Non-Responders and from 0.6832 to 0.6024 in Responders, a much larger drop in Non-Responders.
* **`TOX` rises with treatment in both groups** (0.1164 to 0.2174 in Non-Responders; 0.1144 to 0.2065 in Responders), so on these means it does not separate the response groups.
* **`LAG3` is highest in post-treatment Non-Responders** (0.9400, up from 0.4745), compared with 0.8078 in post-treatment Responders. The difference between groups post-treatment is modest relative to the within-group change.
* **`TIGIT` is higher in Responders** (1.0667 pre, 1.4124 post) than in Non-Responders (0.7481 pre, 0.5260 post), and moves in opposite directions with treatment.
* **`HAVCR2` expression is low throughout** (0.0997 to 0.1908), consistent with the sparse signal in the UMAP panel of Figure 2.
* **`PDCD1` varies little** across the four groups (0.3104 to 0.3838).

Taken together, the data support a different CD8 state distribution in each response group rather than a single shared exhaustion ordering. Group means mix cell types; no per-cluster or per-patient test was performed.

![CD8+ T-Cell Trajectory](results/02_trajectory/fig2_cd8_trajectory.png)

*Figure 2. CD8+ UMAP colored by Palantir pseudotime, response group, `TCF7`, and `HAVCR2`. The lowest pseudotime values (the root region) sit in a Non-Responder-enriched part of the embedding, and `HAVCR2` signal concentrates in a few discrete islands.*

### 4.3 Differential Ligand–Receptor Signaling (`results/03_cell_comm/`)

`differential_lr_network.csv` contains 50,270 interactions present in both groups' LIANA results. 16,266 have a positive `specificity_gain_nonresponder`. 20,357 have a Responder specificity rank of exactly 1.0, so the top of the sorted table is populated by interactions that are specific in Non-Responders and at the floor of the ranking in Responders.

**Top 15 interactions overall (sorted by `specificity_gain_nonresponder`)**

| # | Source | Target | Ligand | Receptor | Spec. rank NR | Spec. rank R | Mag. rank NR | Mag. rank R | Gain |
| ---: | :--- | :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| 1 | CD8_act_T_cells | B_cells_1 | CXCL13 | CXCR5 | 0.0262 | 1.0000 | 0.5135 | 0.9105 | 0.9738 |
| 2 | Tumor_2 | Tumor_2 | LAMB3 | CD44 | 0.0324 | 1.0000 | 0.0788 | 0.3625 | 0.9676 |
| 3 | Tregs | B_cells_2 | CD70 | TNFRSF13B | 0.0340 | 1.0000 | 0.7796 | 1.0000 | 0.9660 |
| 4 | Tumor_1 | Myofibroblasts | BMP2 | ENG | 0.0368 | 1.0000 | 0.8047 | 0.3178 | 0.9632 |
| 5 | B_cells_2 | CAFs | ST6GAL1 | EGFR | 0.0396 | 1.0000 | 0.4732 | 1.0000 | 0.9604 |
| 6 | DCs | B_cells_2 | CD70 | TNFRSF13B | 0.0094 | 0.9696 | 0.8205 | 0.8001 | 0.9601 |
| 7 | Tumor_2 | Tumor_2 | IL36G | IFNAR2 | 0.0422 | 1.0000 | 0.4942 | 0.5419 | 0.9578 |
| 8 | NK_cells | pDCs | TGFB1 | TGFBR1_TGFBR2 | 0.0423 | 1.0000 | 0.4145 | 0.8790 | 0.9577 |
| 9 | Tumor_2 | Tumor_2 | TNFSF10 | TNFRSF10A | 0.0439 | 1.0000 | 0.9563 | 0.9594 | 0.9561 |
| 10 | Tumor_2 | Tumor_2 | JAG1 | CD46 | 0.0451 | 1.0000 | 0.3840 | 1.0000 | 0.9549 |
| 11 | Endothelial | B_cells_2 | JAM2 | ITGA4_ITGB1 | 0.0459 | 1.0000 | 0.9456 | 0.5170 | 0.9541 |
| 12 | Tumor_2 | Tumor_1 | LAMB3 | CD44 | 0.0491 | 1.0000 | 0.1031 | 0.4840 | 0.9509 |
| 13 | Myofibroblasts | Tumor_2 | THBS2 | CD47 | 0.0582 | 1.0000 | 0.6553 | 1.0000 | 0.9418 |
| 14 | B_cells_2 | Myofibroblasts | ST6GAL1 | EGFR | 0.0717 | 1.0000 | 0.7571 | 1.0000 | 0.9283 |
| 15 | CAFs | B_cells_2 | MDK | ITGA4_ITGB1 | 0.0737 | 1.0000 | 0.6301 | 0.4861 | 0.9263 |

**Top 10 interactions targeting CD8+ T cells (the subset plotted in Figure 3)**

All ten share a Non-Responder specificity rank of 0.0737 and a Responder rank of 1.0000, so their gain is identical (0.9263); their order in the file is a tie, not a ranking.

| Source | Target | Ligand | Receptor | Mag. rank NR | Mag. rank R |
| :--- | :--- | :--- | :--- | ---: | ---: |
| Endothelial | CD8_act_T_cells | TGM2 | ITGB1 | 0.8470 | 0.6136 |
| B_cells_2 | CD8_act_T_cells | HLA-C | CD8A | 0.0005 | 0.0032 |
| Tcell_prolif | CD8_ex_T_cells | CLEC2D | KLRB1 | 0.2055 | 0.4145 |
| Myofibroblasts | CD8_act_T_cells | LUM | ITGB1 | 0.4243 | 0.8397 |
| Tumor_1 | CD8_mem_T_cells | BMP2 | ACTR2 | 0.8248 | 1.0000 |
| CD8_act_T_cells | CD8_ex_T_cells | HLA-B | CD8A | 0.0007 | 0.0038 |
| B_cells_2 | CD8_act_T_cells | HLA-B | CD8A | 0.0003 | 0.0008 |
| CD8_act_T_cells | CD8_act_T_cells | HLA-DPB1 | LAG3 | 0.0752 | 0.5854 |
| pDCs | CD8_act_T_cells | HLA-B | CD8A | 0.0003 | 0.0005 |
| Myofibroblasts | CD8_act_T_cells | ANGPT1 | ITGB1 | 0.8838 | 0.6036 |

Low magnitude ranks for the `CD8A` rows (0.0003 to 0.0038 in both groups) mean the MHC-I–CD8 signal is strong in both groups; the difference lies in specificity. A further set of tied CD8-targeted interactions (for example `HLA-E`→`CD8B`, `CLEC2D`→`KLRB1` from `Tregs`, and `HLA-A`→`CD8A`) follows in the file.

**Interpretation**

* **Checkpoint-related axes are more specific in Non-Responders.** `HLA-DPB1`→`LAG3` on `CD8_act_T_cells` is the canonical MHC-II–LAG3 inhibitory interaction and fits the high `LAG3` in post-treatment Non-Responder CD8 cells (0.9400, Section 4.2). `CLEC2D`→`KLRB1` (LLT1–CD161) is an inhibitory lectin axis reported on NK and T cells.
* **Antigen-presentation-type signals toward CD8 cells.** `HLA-B`/`HLA-C`→`CD8A` and `HLA-E`→`CD8B` represent MHC class I–CD8 coreceptor engagement. In this dataset they are specific in Non-Responders, where `CD8_act_T_cells` are most abundant (Section 4.1).
* **Stromal and matrix signals toward CD8 cells.** `LUM`, `TGM2`, and `ANGPT1` with `ITGB1` indicate integrin-mediated contacts from `Myofibroblasts` and `Endothelial` cells onto `CD8_act_T_cells`, consistent with a stromal niche in the Non-Responder TME.
* **Immunosuppressive and tumor-intrinsic axes.** `NK_cells`→`pDCs` via `TGFB1`–`TGFBR1_TGFBR2` is a TGF-β axis. Several top interactions are autocrine `Tumor_2`→`Tumor_2` signals (`LAMB3`–`CD44`, `IL36G`–`IFNAR2`, `TNFSF10`–`TNFRSF10A`, `JAG1`–`CD46`).
* **`CXCL13`–`CXCR5` ranks first.** `CD8_act_T_cells`→`B_cells_1` is specific in Non-Responders (rank 0.0262) and at the floor in Responders (1.0000), even though `B_cells_1` expand strongly in post-treatment Responders. The score uses pooled pre/post cells and 316 `CD8_act_T_cells` in Responders against 3,882 in Non-Responders, so this result likely reflects cluster abundance and the `expr_prop=0.1` filter as much as pathway biology.

![LIANA+ Differential Signaling](results/03_cell_comm/fig3_liana_signaling.png)

*Figure 3. Top 20 interactions targeting CD8+ clusters, ranked by Non-Responder specificity-rank gain.*

---

## 5. Repository Structure

```text
tme-scrna-trajectory-nf/
├── .gitignore                       # Excludes data/, work/, .nextflow*, and *.h5ad
├── README.md                        # This document
├── main.nf                          # DSL2 entry-point workflow
├── nextflow.config                  # Executor, resources, Conda settings, input paths
├── envs/
│   └── tme_env.yml                  # Python 3.12 single-cell environment
├── modules/
│   ├── qc_integrate.nf              # QC_INTEGRATE process
│   ├── trajectory.nf                # TRAJECTORY process
│   └── cell_comm.nf                 # CELL_COMM process
├── bin/
│   ├── 01_qc_integrate.py           # Stage 1
│   ├── 02_trajectory.py             # Stage 2
│   └── 03_cell_comm.py              # Stage 3
├── data/                            # Raw GEO downloads (not tracked)
└── results/
    ├── 01_integration/
    │   ├── fig1_tme_umap.png
    │   ├── qc_cell_counts.csv
    │   └── integrated.h5ad          # 1.66 GB, not tracked
    ├── 02_trajectory/
    │   ├── fig2_cd8_trajectory.png
    │   └── cd8_pseudotime_summary.csv
    └── 03_cell_comm/
        ├── fig3_liana_signaling.png
        └── differential_lr_network.csv
```

`results/01_integration/integrated.h5ad` is 1.66 GB and is excluded through `.gitignore` because GitHub rejects files above 100 MB. It is regenerated by `QC_INTEGRATE`, and both downstream stages read it from the Nextflow work directory, so no manual step is needed.

---

## 6. Installation and Reproduction Guide

### Prerequisites

* Nextflow (tested on 26.10.7)
* Conda or Mamba (Miniforge recommended on Apple Silicon, `osx-arm64`)
* About 14 GB of RAM; the counts matrix is read as a dense table before conversion to sparse format

### Step 1: Download GSE123813

```bash
mkdir -p data
curl -fL --retry 3 -o data/GSE123813_bcc_scRNA_counts.txt.gz \
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE123nnn/GSE123813/suppl/GSE123813_bcc_scRNA_counts.txt.gz"
curl -fL --retry 3 -o data/GSE123813_bcc_all_metadata.txt.gz \
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE123nnn/GSE123813/suppl/GSE123813_bcc_all_metadata.txt.gz"
```

### Step 2: Run the pipeline

```bash
nextflow run main.nf -resume
```

Conda environments are created automatically from `envs/tme_env.yml`. To use other input locations or an alternate output directory:

```bash
nextflow run main.nf -resume \
  --counts   /path/to/GSE123813_bcc_scRNA_counts.txt.gz \
  --metadata /path/to/GSE123813_bcc_all_metadata.txt.gz \
  --outdir   /path/to/results
```

### Environment pin on macOS ARM64

`envs/tme_env.yml` must pin `umap-learn=0.5.12` alongside `scanpy=1.11.5`:

```yaml
dependencies:
  - python=3.12
  - scanpy=1.11.5
  - umap-learn=0.5.12
```

In `umap-learn` 0.6.0, `fuzzy_simplicial_set` raises a Numba `TypingError` on Apple Silicon when `scanpy.pp.neighbors()` passes non-contiguous slices of `knn_dists` for datasets larger than 8,192 cells. This dataset has 53,005 cells, so the error is triggered during neighbor-graph construction. Pinning 0.5.12 avoids it.

The scripts also include a small compatibility shim that adds `getnnz` to `scipy.sparse.csr_array` when it is missing, which some Scanpy and Scrublet code paths require.

---

## 7. Methodological Limitations and Future Directions

1. **No statistical testing.** Tables report group means and rank differences without p-values, confidence intervals, or per-patient replication. With 6 and 5 patients per group, per-cell comparisons would be pseudoreplicated; patient-level pseudobulk or mixed models are needed before any difference is called significant.
2. **Compartment sorting and sampling.** CD45+ and CD45− fractions were sorted separately, so proportions such as `B_cells_1` (30.7% of post-treatment Responder cells) or Responder pre-treatment tumor cells (28 and 12 cells) reflect sequencing depth per compartment as well as biology. Per-patient composition is not in `qc_cell_counts.csv`.
3. **Tissue dissociation.** Dissociation removes spatial context. LIANA+ outputs are transcriptional potential for ligand–receptor signaling, not evidence of physical contact.
4. **Ligand–receptor scoring caveats.** Pre- and post-treatment cells are pooled within each response group, and the differential metric is a difference of ranks, with 20,357 Responder ranks tied at 1.0. Interactions involving clusters that are rare in one group (for example `Tumor_2` and `B_cells_2` in Responders) can reach the top of the list because of cell-number and `expr_prop` effects. A treatment-stratified analysis with a permutation-based group contrast is a natural next step.
5. **Trajectory root.** The Palantir start cell is the single cell with the highest `TCF7`, which is sensitive to dropout and noise. Multiple roots or a cluster-level root, and terminal-state probabilities, would give a more robust ordering.
6. **TCR clonotype integration.** GSE123813 includes paired TCR data. Linking clonotype expansion and novelty to pseudotime would directly test the clonal replacement reported by Yost *et al.* in the exhaustion states defined here.
7. **Spatial validation.** Top ligand–receptor axes should be checked for co-localization in public skin-cancer spatial data (10x Visium, Xenium), particularly the MHC-II–LAG3 and `CLEC2D`–`KLRB1` axes.
8. **Annotation.** CellTypist labels are generated but the analysis uses the curated GEO cluster labels. Agreement between the two has not been quantified.

---

## 8. References

* Yost, K. E. *et al.* Clonal replacement of tumor-specific T cells following PD-1 blockade. *Nat Med* **25**, 1251–1259 (2019). GEO: [GSE123813](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE123813).
* Di Tommaso, P. *et al.* Nextflow enables reproducible computational workflows. *Nat Biotechnol* **35**, 316–319 (2017).
* Wolf, F. A., Angerer, P. & Theis, F. J. SCANPY: large-scale single-cell gene expression data analysis. *Genome Biol* **19**, 15 (2018).
* Korsunsky, I. *et al.* Fast, sensitive and accurate integration of single-cell data with Harmony. *Nat Methods* **16**, 1289–1296 (2019).
* Domínguez Conde, C. *et al.* Cross-tissue immune cell analysis reveals tissue-specific features in humans. *Science* **376**, eabl5197 (2022). (CellTypist `Immune_All_Low` model.)
* Setty, M. *et al.* Characterization of cell fate probabilities in single-cell data with Palantir. *Nat Biotechnol* **37**, 451–460 (2019).
* Dimitrov, D. *et al.* LIANA+ provides an all-in-one framework for cell–cell communication inference. *Nat Cell Biol* **26**, 1613–1622 (2024).
