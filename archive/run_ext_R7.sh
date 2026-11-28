#!/bin/bash
cd "$(dirname "$0")"
Rscript R/run_pcalg.R R7 2>&1 | grep -E "R7|Error" | sed 's/^ TRUE//' > results/pcalg_R7.log
Rscript R/run_tpc.R 3 R7 2>&1 | grep -E "R7|Error" | sed 's/^ TRUE//' > results/tpc_R7.log
Rscript R/run_bnlearn.R R7 2>&1 | grep -E "skel_err|Error" | sed 's/^ TRUE//' > results/bnlearn_R7.log
Rscript R/tests_vars_pkg.R > results/vars_check_R7.log 2>&1
python3 R/run_tigramite.py R7 > results/tigramite_R7.log 2>&1
for t in tests_heur tests_glasso_pkg tests_huge_pkg tests_sin_pkg; do Rscript R/$t.R > results/${t}_R7.log 2>&1; done
echo done > results/EXTDONE_R7
