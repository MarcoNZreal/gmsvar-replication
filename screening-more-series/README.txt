Screening with three to six series
==================================
Code for the simulation with randomly drawn structures, three to six series and
two lags, in "When conditional independence screening prevents structural
recovery in vector autoregressions".

Needs base R and a C compiler (Rtools on Windows). The scripts compile search.c
when they first run. Change to this folder and run

    Rscript --vanilla verify.R
    Rscript --vanilla simulations.R

verify.R       checks the compiled search, the screens and the structure counts
               against full enumeration in separate R code with three series
simulations.R  10,000 series in each of 12 settings (seeds 27001 to 27012), then
               the computing times (seed 27100). About 10 minutes on two cores
functions.R    random models and one replication
search.c       screens and exact search by branch and bound over the lags

Methods: none, bic, order and fixed are no screen, the BIC screen, the
order-aware screen and the 5% screen, all with the BIC search. none.ext and
order.ext use the extended BIC (gamma = 0.5) in the search.

results/summary.csv        means per setting: recovery, retention of all true
                           links, pairs kept, log10 number of structures,
                           missed and false links, regressions in the search
results/paired.csv         paired differences with standard errors; "below" is
                           the proportion of models in which a true link has a
                           partial correlation below sqrt(log N / N)
results/times.csv, times_summary.csv   seconds per series on one core, N = 1000
results/sessionInfo.txt
