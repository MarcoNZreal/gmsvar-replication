# Replication material: graphical identification of structural VARs

Code, data and results behind two papers by M. Reale, A. Lin, G. Tunnicliffe Wilson, C. Price and B. Robertson:

* **Paper 1** — *Graphical identification of structural vector autoregressions by penalised-likelihood search over orderings* (main paper and supplement);
* **Paper 2** — *Graphical identification of structural vector autoregressions in practice: screening, stability of the arrows and the R package gmsvar*.

The methods are in the R package **gmsvar**, version **0.5.0** (https://github.com/MarcoNZreal/gmsvar, tag `v0.5.0`):

```r
remotes::install_github("MarcoNZreal/gmsvar@v0.5.0")
```

## Layout

| Folder | What it holds |
|---|---|
| `archive/` | The replication archive of the originally submitted manuscript, with two later changes applied: four scripts now set the penalty explicitly (`ebic_gamma = 0` in `kk_sim.R`, `k30_sim.R`, `run_gmsvar_R7.R`; a `gamma` argument in `order_sim.R`), and the application scripts use the window-row bootstrap of gmsvar 0.5.0 with 2000 resamples. Its own `README.md` describes the base study and the third-party packages. Scripts are run from `archive/`. |
| `revision/scripts/` | Every study added during revision. Scripts are run from `revision/` (for example `cd revision; Rscript scripts/table4_050.R 3 K20,K25,K30`), except `k15_bic_050.R`, which is run from `archive/`. |
| `revision/results/` | The result files the revision scripts write, so that every number can be checked without rerunning. |
| `revision/py/` | `load_dynotears.py`, which loads DYNOTEARS from causalnex without its optional torch dependency. |

`archive/data/macro_us.csv` is the six US quarterly series (statsmodels `macrodata`, from FRED and BLS, public domain; transformations in `archive/README.md`).

## Where each table and figure comes from

Paper 1, main text:

| Item | Script(s) | Result file(s) |
|---|---|---|
| Table 1 (small systems) | `archive/R/dag_sim.R` (tags `x1`, `x2`), `archive/R/dag_sim_ebic.R` | `archive/results/dag_x*.csv`, `dagebic_x*.csv` |
| Table 2 (published learners) | archive `run_*` scripts and `export_tig*.R`; `revision/scripts/run_tges.R`, `run_dynotears.py`, `ours_on_tig.R`, `export_truthdir.R`, `k15_matched.R` | `archive/results/`, `revision/results/tges_all.csv`, `dynotears_all.csv`, `ours_on_tig.csv`, `k15_matched.csv` |
| BiDAG paragraph | `run_bidag_full.R` (BiDAG 2.1.4 as distributed; `bidag_check.R` checks its output convention) | `bidag_full_vs_gmsvar.csv` |
| Table 3 (search and penalty separated) | `arcsearch.R`, `crossed.R`, `crossed_sub.R`, `crossed_collect.R`, `crossed_budget.R`, `k50_restarts.R` | `crossed_all.csv`, `crossed_budget_R7.csv`, `k50_restarts_all.csv` |
| Table 4 (larger systems) | `table4_050.R` (argument 3 = three restarts; 0 reproduces the archive exactly), `table45_combine.R` | `table4_050_r3.csv`, `table4_050_r0.csv` |
| Table 5 (γ sensitivity) | `table5_gamma.R`, `table45_combine.R`; rows up to k = 15 from `archive/R/gamma_small.R` | `table5_gamma_r3.csv` |
| §6.4, lower BIC than the true graph at k = 30 | `k30_check_050.R` | `k30_check_050.csv` |
| Table 6 (lag density) | `lag_density.R` via `lagdens_run.sh`, `lagdens_collect.R`; "reported arrows correct": `lag_precision.R`, `lag_precision_summary.R` | `lag_density_*.csv`, `lag_precision_all.csv` |
| §6.5, other lag structures | `lag_designs.R` via `lag_run.sh`, `lag_collect.R` | `lag_designs_*.csv` |
| §6.6, lag order | `archive/R/order_sim.R 2 0.5` | `order_sim_ebic.csv` |
| Figure 1 and §7 (macro fit, bootstrap) | `archive/R/real_data_gmsvar.R`, `make_fig_real_window.R` | `archive/results/real_*.csv`, `paper/figures/fig_real_window.pdf` |
| §7, bootstrap calibration | `boot_calib050.R` | `boot050_calib.csv`, `boot050_data_B2000.csv` |
| §7, split at 1984 and its calibration | `archive/R/real_data_split.R`, `split_calib.R` | `archive/results/real_split.csv`, `split_calib.csv` |
| §7, lag-exclusion sensitivity | `macro_lag_sensitivity.R` (single additions), `macro_lag_sensitivity3.R` (minimal sets), `macro_lag_sensitivity4.R` (bill rate → inflation) | `macrosens/` |
| §7, fixed-lag bootstrap comparisons | `macro_fixedlag_perarrow4.R`, `macro_fixedlag_reorient.R`, `macro_reorient_control.R` (second set of 2000 resamples, seeds 970000 + b) | `macro_fixedlag_perarrow4.csv`, `macro_fixedlag_reorient.csv`, `macro_reorient_control.csv` |

Paper 1, supplement:

| Item | Script(s) | Result file(s) |
|---|---|---|
| Study index, implementation checks | archive `check_fast_exact.R`, `check_best_subset.R`, `tests_heur*.R` | `archive/results/check_*` |
| Small systems with all restrictions; k = 15 | archive `dag_sim.R` (tag `k15`), `dag_sim_ebic.R`; BIC cells rerun with 0.5.0 by `k15_bic_050.R` | `archive/results/dag_k15_*`, `revision/results/k15_050/` |
| γ sensitivity (full table) | as Table 5 | as Table 5 |
| DYNOTEARS grid, direction table | `run_dynotears.py` | `dynotears_*.csv` |
| Common-score comparison in detail | as Table 3 | `crossed/`, `k50r/` |
| Lag structure and orientation | as Table 6 and §6.5 | `lagdens/`, `lagdes/` |
| Unknown lag order | `archive/R/order_sim.R` | `order_sim_ebic.csv`, `archive/results/order_*` |
| Block length | `block_length.R` | `block050_B2000.csv` |

Paper 2:

| Item | Script(s) | Result file(s) |
|---|---|---|
| Code listings and timings (Table 3 of Paper 2) | `paper2_listings.R` | printed output |
| Screening theory evidence: edge selection, ROC, search after a screen | archive `cig_sim.R`, `dag_sim.R`, `screen_sim.R`, `glasso_sim.R`, `k30_sim.R`, `make_ext.R` | `archive/results/cig_*`, `dag_*`, `paper/figures/fig_roc.pdf` |
| One hundred variables | `archive/R/k100_sim.R` | `archive/paper/tables/tab_k100.tex` |
| Application | as Paper 1, §7 | as Paper 1, §7 |

Files in `revision/results/` not listed above are earlier runs kept for the record: `boot_calib.csv`, `boot_data.csv` (bootstrap of raw-series blocks, replaced by the window-row bootstrap), `block050.csv` (1000 resamples, replaced by `block050_B2000.csv`), `bidag_vs_gmsvar.csv` (BiDAG built without Rgraphviz; identical to the full build), `macro_fixedlag_perarrow.csv` (three-way coding, replaced by the four-way file), `order_sim_saved.csv`.

## Software

R 4.3.3; gmsvar 0.5.0; pcalg 2.7-12; BiDAG 2.1.4 with Rgraphviz 2.56.0, graph 1.80.0 and RBGL 1.78.0 (Bioconductor); TGES from https://github.com/tobiaselar/TGES at commit 2c40a66 (pass the path to its `TGES_function.R` to `run_tges.R`); Python 3 with causalnex 0.12.2 (numpy 2.5.3, pandas 3.0.5, scikit-learn 1.9.1), tigramite 5.2.10.1. The remaining packages and versions of the base study are listed in `archive/README.md`. Scripts use the `parallel` package with two cores.

Versions 0.2 to 0.5.0 of the gmsvar search return identical graphs for the search over all orderings and for the local search without restarts (all 360 fits of Table 4 checked). The local search with random restarts can return a different graph in a small share of fits across versions; every table that uses it was rerun with 0.5.0.

## Approximate running times (two cores)

Table 4 with three restarts: about 2.5 hours, half of it the fifty-variable fits; Table 5: about 3.5 hours; Table 3 and the fifty-variable restarts: several hours; TGES at k = 15: about 150 s per fit; the lag-density and lag-design studies: under an hour each; the application scripts, calibration and macro checks: minutes each.

## Licence

Code: GPL (>= 2), as gmsvar. Data: public domain (see above). Result files: CC BY 4.0.
