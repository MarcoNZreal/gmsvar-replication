#!/bin/bash
cd "$(dirname "$0")/.."
for v in "$@"; do Rscript scripts/lag_density.R $v > results/lagdens/$v.log 2>&1; done
