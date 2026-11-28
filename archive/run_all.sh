#!/bin/bash
# Reproduce the study (the base study takes about 8 hours on 2 cores; the larger systems of the 0.4 stage several days, k = 100 most of it). Run from this directory.
# Requirements: see README.md. Third-party packages are only needed for the comparison scripts marked (ext).
set -e; mkdir -p results tig paper/tables paper/figures; export R_LIBS=${R_LIBS:-}
Rscript R/tests.R > results/tests.log 2>&1
for t in main m1b nongauss; do Rscript R/cig_sim.R $t 2 > results/cig_$t.log 2>&1; done       # M1, M1b and the random designs R7
for t in m1 sweep m2 sweep2 full2 gl1 gl2 x1 x2 k15; do Rscript R/dag_sim.R $t 2 > results/dag_$t.log 2>&1; done   # tag m2/sweep2/full2/gl2/x2 now run R7
Rscript R/screen_sim.R m1 2; Rscript R/screen_sim.R m2 2; Rscript R/screen_sim.R k15 2
Rscript R/glasso_sim.R main 2; Rscript R/cig_sim.R k15 2; Rscript R/order_sim.R 2                # order_sim needs gmsvar installed
Rscript R/glasso_population.R
Rscript R/real_data_gmsvar.R > results/real_gmsvar.log 2>&1; Rscript R/real_data_compare.R      # application (needs gmsvar)
Rscript R/real_data_sim.R 100 > results/real_sim.log 2>&1; Rscript R/real_data_sim_arrows.R > results/real_sim_arrows.log 2>&1   # simulation from the fitted macro SVAR
# external-package comparisons (ext): export series, then run each learner on the same series
Rscript R/export_tig.R; Rscript R/export_tig_R7.R
Rscript R/run_pcalg.R R7 M1 K15; Rscript R/run_tpc.R 3 R7 M1 K15; Rscript R/run_bnlearn.R R7 M1 K15
python3 R/run_tigramite.py R7 M1 K15; python3 R/run_ges.py M1
Rscript R/run_gmsvar_R7.R; Rscript R/run_pcts_R7.R
for t in tests_glasso_pkg tests_huge_pkg tests_sin_pkg tests_vars_pkg tests_heur tests_heur_R7; do Rscript R/$t.R > results/$t.log 2>&1; done
# ---- gmsvar 0.4 stage: install the package first (R CMD INSTALL gmsvar_0.4.2.tar.gz) ----
# extended BIC on the series of Table 1 and Table S2, and on the published-learner series
for t in x1 x2 k15; do Rscript R/dag_sim_ebic.R $t > results/dagebic_$t.log 2>&1; done
Rscript R/run_gmsvar_ext_ebic.R; Rscript R/run_pcts_tig.R > results/pcts_tig.log 2>&1
Rscript R/run_tpc.R 3 M1 > results/tpc_M1.log 2>&1                                              # Model 1 cell of Table 2
# larger systems: screens with the BIC (k = 20, 30, 50), then BIC vs extended BIC vs ANW (k = 20, 25, 30, 50)
Rscript R/kk_sim.R 20 6 '300,1000,3000' 'none,GMTS .05,BIC,SIN,AGL,ANW'; Rscript R/kk_collect.R 20
Rscript R/k30_sim.R 6; Rscript R/k30_collect.R; Rscript R/k30_search_check.R
Rscript R/kk_sim.R 50 4 '1000' 'none,GMTS .05,ANW'; Rscript R/kk_collect.R 50
Rscript R/ebic_sim.R > results/ebic.log 2>&1; Rscript R/ebic_more.R > results/ebic_more.log 2>&1; Rscript R/ebic_collect.R
Rscript R/ebic_small.R > results/ebic_small.log 2>&1
Rscript R/k100_sim.R > results/k100.log 2>&1                                                     # k = 100 (about two days on 2 cores)
Rscript R/gamma_small.R > results/gamma_small.log 2>&1; Rscript R/gamma_large.R > results/gamma_large.log 2>&1; Rscript R/gamma_collect.R
# application with the extended BIC, subsample split, compelled arrows, lag caveat
Rscript R/real_data_ebic.R; Rscript R/real_data_split.R > results/real_split.log 2>&1; Rscript R/compelled_count.R
Rscript R/test_lag_caveat.R > results/test_lag_caveat_ebic.log 2>&1; Rscript R/test_lag_caveat2.R > results/test_lag_caveat2_ebic.log 2>&1
# implementation checks (Supplement S7 and Section 6.4)
Rscript R/check_fast_exact.R; Rscript R/check_exact_k10.R
for a in "M1 100 200" "M1 200 200" "M1 500 200" "M1 2000 200" "R7 200 40" "R7 500 40" "R7 2000 40" "R7 10000 40"; do Rscript R/check_best_subset.R $a; done
Rscript R/check_best_subset_collect.R
for n in 300 1000; do for g in 0 0.5; do Rscript R/check_full_k15.R $n 3 $g; done; done
# tables and figures for the paper (order matters: make_tab_dag_ebic.R edits the tables written by make_ext.R)
Rscript R/make_tables.R; Rscript R/make_figures.R; Rscript R/make_ext.R; Rscript R/make_glasso.R
Rscript R/make_tab_dag_ebic.R; Rscript R/make_tab_ebic.R; Rscript R/make_tab_rest.R; Rscript R/real_data_compare.R; Rscript R/make_fig_real_window.R
