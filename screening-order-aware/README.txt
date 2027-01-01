Order-aware screening and the general threshold
===============================================
R code for Tables 3 and 4 and the United States data example in
"When conditional independence screening prevents structural recovery in
vector autoregressions". Table 2 is reproduced by ../screening.

Only base R is needed. Change to this folder and run

    Rscript --vanilla simulations.R
    Rscript --vanilla us_macro.R
    Rscript --vanilla us_macro_extended.R
    Rscript --vanilla verify.R

simulations.R  Tables 3 and 4 and the a = 0.10 results. About 13 minutes on two
               cores. Every setting has its own seed (17592 to 17623), so the
               number of cores does not change the results.
us_macro.R     the 36 pairs of United States series, with one to four lags
us_macro_extended.R  the same pairs with the extended BIC in the search
verify.R       checks the vectorised search against full enumeration of all 768
               or 12,800 structures, and the tables against the raw results
functions.R    simulation, screens and exact BIC search

results/simulations.csv  one row per setting. none, bic and order are recovery
                         proportions; *.retained is retention of all true links;
                         *.candidates is the mean number of admissible structures
results/table3.csv, table4.csv, us_macro.csv, us_macro_extended.csv, sessionInfo.txt

data/us_macro_quarterly.csv  quarterly series, 1959 to 2009, extracted from the
macrodata set of the Python library statsmodels (public domain; from the Federal
Reserve Bank of St. Louis and the Bureau of Labor Statistics).
