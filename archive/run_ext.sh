#!/bin/bash
# Extension: k = 15 design, penalised screens, PC-type learner.  Run from gm_R/.
Rscript R/tests_heur.R > results/tests_heur.log 2>&1
Rscript R/tests_k15.R > results/tests_k15.log 2>&1
Rscript R/tests_pc.R > results/tests_pc.log 2>&1
Rscript R/cig_sim.R k15 2 > results/cig_k15.log 2>&1
for t in m1 m2 k15; do Rscript R/screen_sim.R $t 2 > results/screen_$t.log 2>&1; done
for t in x1 x2 k15; do Rscript R/dag_sim.R $t 2 > results/dag_$t.log 2>&1; done
echo ALLDONE > results/EXTDONE
