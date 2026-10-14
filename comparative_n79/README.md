# Comparative CNV analysis: Black Bengal goat (BBG) vs public goat genomes (n = 79)

Code and small result tables for the BMC Genomics manuscript on copy-number-variable regions (CNVRs) in 22 BBG genomes compared with 57 public goat genomes (BioProject PRJNA1502507 for the new BBG data; public runs in `reports/run_to_study.tsv`). 1,366 common and rare CNVRs were tested.

## Pipeline (run order)
| Step | Scripts |
|---|---|
| Resolve and fetch public runs, align | `01_resolve_runs.sh`, `02*_fetch_align*.sh`, `05_sra_fetch_align_one.sh`, `06_run_sra_downloads.sh`, `07/08_finish_own*.sh` |
| CNV calling (CNVpytor, 100 bp, 8x downsampled) | `03_cnvpytor_one*.sh`, `04*_watch_and_cnv*.sh`, `10/11_recall_*` |
| CNVR merge and filters (e1<0.01, q0<0.5, pN<0.5, dG>=50 kb, size>=10 kb) | `09_merge_filter_cnv.py`, `12_summarize_bin.py`, `13_cnvr_analysis.py` |
| Group tests (Fisher, BH-FDR<0.05, abs(delta freq)>=0.4) | `14_group_analysis.py`, `22*_group_diff_*.py` |
| Annotation, QTL overlap | `16_annotate_cnvr.py`, `17_products_qtl.py` |
| Depth validation (samtools bedcov, MAPQ>=10, Mann-Whitney) | `18_bedcov_validate.py`, `23_validate_union_n79.py`, `24_depth_group_test.py` |
| Final candidates and tables | `19_final_candidates.py`, `20_final_*`, `25_final_tables_n79.py`, `26_n79.py` |
| PCA, FST/VST | `27_pca_figure.py`, `31_fst_vst.py` |
| Robustness checks (label permutation, BBG down-sampling, leave-one-project-out) | `16_robustness_checks.py` (seed 42) |

Where a script exists in `_n78` and `_n79` versions, the `_n79` version produced the reported results; earlier versions are kept for provenance.

## Reproducing the robustness checks
    python3 scripts/16_robustness_checks.py comparative_n79 > check.out
    diff check.out results/16_robustness_checks.out

Requires Python 3, pandas, numpy, scipy.

## Not included
BAM files and per-base depth tables (large). The BBG BioSamples and SRA runs are on hold until 2027-03-31 or publication, whichever is first.
The supplementary sample table in `reports/` (`supp_sample_table_n78.tsv`) is the version read by the robustness script and will be replaced by the n = 79 table.
