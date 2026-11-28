#!/bin/bash
for t in m1 sweep m2 sweep2 full2; do Rscript R/dag_sim.R $t 2 > results/dag_$t.log 2>&1; done
echo ALLDONE > results/ALLDONE
