# Human Adipose Atlas

Analysis code for *A paired single-nucleus atlas links depot-selective human adipose cell states to longitudinal remodeling after weight loss*.

The atlas contains 347,839 nuclei from 20 donors. The comparison of subcutaneous (SAT) and visceral (VAT) adipose tissue uses 17 donors with samples from both depots. Independent longitudinal cohorts provide paired SAT measurements before and after weight loss.

## Data sources

| Analysis | Data |
| --- | --- |
| Discovery | Cell Annotation Platform project 867, dataset 2725 (217,328 nuclei; 7 paired donors); [GSE176171](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE176171) (130,511 nuclei; 10 paired donors) |
| External depot comparison | Efthymiou et al., [CELLxGENE collection](https://cellxgene.cziscience.com/collections/6b701826-37bb-4356-9792-ff41fc4c3161), dataset a2f61ea6-e115-4304-a674-0ce025e98788 |
| External mapping | GSE184687, GSE129363, GSE155960, GSE156110, GSE163830 and Tabula Sapiens Fat |
| Longitudinal analysis | [SCP2849](https://singlecell.broadinstitute.org/single_cell/study/SCP2849) and [SCP3116](https://singlecell.broadinstitute.org/single_cell/study/SCP3116) (GSE295708) |

Obtain expression matrices and annotations from the source archives under their access terms. For the pathway analyses, place the Hallmark, GO Biological Process and Reactome human symbol GMT files from MSigDB v2026.2.Hs in `analysis/82_stage106_ko_pathways_v1/` under the project directory.

## Running the analyses

The project directory is `paired_sat_vat_independent_then_integrated_v1/`. In the table below, **core** refers to its `scripts/core/` folder. Numbers identify pipeline stages and match the intermediate filenames. Numbered study scripts are in `study/scripts/`.

Run top-level and study scripts from the repository root. Run scripts in each project analysis subdirectory from that subdirectory. For stages that read source scripts from the server scripts folder, place the corresponding core files under `work/server/scripts/`. Set `SCRNA_ROOT` to an absolute path where supported. Other working directories include `work/mapping`, `work/anchors` and `work/benchmark`.

The analyses run in stages. Some require study-specific manifests, manually reviewed annotation tables and intermediate exports from earlier steps. These files and the raw data are not bundled. Check each script's input paths before running it and copy server exports to the corresponding analysis directories.

| Results | Scripts and inputs |
| --- | --- |
| Figure 1, Table S1 | Start with QC in `scripts/`, then core stages 21–22 and 86–90. Benchmark integration with `study/scripts/server_scib/`. Generate final counts with `figures/composition/build/donors.py`. |
| Figure 2, Table S2 | Core stages 40–85 refine lineages; 33, 89 and 96–97 assess integration and markers. Stage 100 and the neural mapping scripts evaluate transfer. Script 21 plots markers for Figure S2. Script 23 builds Table S2 from four included aggregate cross-tabulations. |
| Figure 3, Tables S3 and S4 | Stage 32 and `fig3_depot_v1/` cover expression and enrichment. Prepare gene indices in `depot_split_v1/`. In `depot_continuous_v1/`, run C1.R, C2.py, run.py, test.py and compact.R in order. Core stage 109 evaluates the external adipocyte programs (Table S4). |
| Figure 4 | Core stages 91–92 estimate broad-class communication and 98–99 evaluate subtype interactions. The top-level fig4 scripts select interactions. |
| Figure 5 | Stage 101, `study/scripts/server_fig5/` and `study/scripts/server_scrna4/` cover external mapping, uncertainty and power calculations. |
| Figure 6, Table S5 | Run stages 102–103, expanded mapping and full-lineage summaries. Study script 11 computes conditional proportions for `fig6g_split_bars.py`. The wl_broad scripts estimate network changes. Use `lama2_scp2849_counts.R` and `weightloss_lama2_axes.py` for Table S5. |
| Figure 7 | Run `scratch/check_scp2849.R` and study script 17 for marker programs. In `fig7_function_v1/` run extract.R, scores.py, test.py, summary.py, plot_fg.py and plot_g_options.py. Study script 25 draws selected panels. |

## State definitions and denominators

Join tables by state ID. The atlas contains 39 states. [Transfer labels](transfer_labels.csv) lists the 18 core reference states and the additional NRCAM/TBX15 adipocyte state (ADP.006). Earlier dictionaries retain the labels used during discovery. Script 17 uses NTN1/PIEZO2 for ASC.011 and SAA1/SCD for ADP.005.

Figure 6G reports fractions among nuclei accepted by both references. Figures 6H–K use all eligible nuclei in each lineage. Figure 7 measures expression independently of state assignment.

## Software

[R packages](R-packages.txt) and [Python dependencies](requirements.txt) list packages used across analyses. Use separate environments for benchmarking and neural transfer. The expanded transfer analysis used torch 2.6.0, scvi-tools 1.3.3, scarches 0.6.1, anndata <0.12, numpy <2 and jax/jaxlib <0.6.

