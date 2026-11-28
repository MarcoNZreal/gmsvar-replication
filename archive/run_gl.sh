#!/bin/bash
# glasso extension: edge-selection ROC (glasso_sim main) is run first, then glasso screens in the DAG step.
while pgrep -f "glasso_sim.R main" > /dev/null; do sleep 10; done
for t in gl1 gl2; do Rscript R/dag_sim.R $t 2 > results/dag_$t.log 2>&1; done
echo ALLDONE > results/GLDONE
