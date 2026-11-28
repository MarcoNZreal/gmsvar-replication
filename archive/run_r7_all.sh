#!/bin/bash
cd "$(dirname "$0")"
ONLY=R7 Rscript R/cig_sim.R main 2 > results/r7_cig_main.log 2>&1
ONLY=R7 Rscript R/cig_sim.R nongauss 2 > results/r7_cig_nongauss.log 2>&1
Rscript R/dag_sim.R m2 2 > results/dag_m2.log 2>&1
Rscript R/dag_sim.R sweep2 2 > results/dag_sweep2.log 2>&1
Rscript R/dag_sim.R full2 2 > results/dag_full2.log 2>&1
Rscript R/dag_sim.R gl2 2 > results/dag_gl2.log 2>&1
Rscript R/screen_sim.R m2 2 > results/screen_m2.log 2>&1
ONLY=R7 Rscript R/glasso_sim.R main 2 > results/r7_glasso_main.log 2>&1
Rscript R/dag_sim.R x2 2 > results/dag_x2.log 2>&1
Rscript R/order_sim.R 2 > results/order_sim.log 2>&1
echo R7DONE > results/R7DONE
