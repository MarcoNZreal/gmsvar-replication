#!/bin/bash
cd "$(dirname "$0")/.."
for v in "$@"; do Rscript scripts/lag_designs.R $v > results/lagdes/$v.log 2>&1; done
