When conditional independence screening prevents structural recovery
in bivariate vector autoregressions

Replication of Section 4 and Table 2
=====================================
Extract the archive, change to the directory containing this file and run

    Rscript --vanilla screening_simulation.R
    Rscript --vanilla verify.R

Alternatively, set that directory as the working directory in R and run
source("screening_simulation.R") followed by source("verify.R").
No packages beyond a standard R installation or external data are needed.
The simulation overwrites the four supplied files in results/. The saved
session information records the reference environment (R 4.5.0).

Design
------
The seed is 17591 with Mersenne-Twister and inversion normal sampling.
The script loops over N, a and gap = b-a in that order. Each of the 16
settings uses 1000 independent series in batches of 100. Keep this order,
batch size and seed to reproduce the exact random draws. Each column of X
and Y is a series. Times 1 and 2 are initial values. Time 201 is the first
response. N counts usable windows, so the last observation is at N+200.

The same sample is used for all three searches in a replication. Each
unrestricted comparison covers all 768 acyclic structures. The two
restricted searches compare the feasible structures at two cutoffs.
Candidate counts refer to feasible models, not elapsed time. The code
computes local scores once and reuses them for each search.

Results
-------
results/table2.csv has the eight rows and six recovery columns of Table 2.
Column suffixes give N. The 5% two-sided t screen is called fixed. The BIC
screen uses sqrt(log(N)). The unrestricted search is called none.

results/replications.csv contains one row per series. N, a, gap and
replicate identify the row. The none column records unrestricted recovery.
For each screen, focal indicates retention of the Y(t-1) to X(t) link,
all indicates retention of all five true links, recovery indicates strict
victory of the true model, and candidates counts admissible structures.
The indicators are 1 for success and 0 otherwise.

results/summary.csv gives cell means for those columns. For the first
results paragraph use N=10000, a=0.10, gap=0.03 and 0.06. For the second
use N=2000, gap=0.06 and both values of a. Multiply proportions by 100
for percentages. No rounding is used during model selection.

Checks
------
The simulation tests the event inclusions for every replication. verify.R
recomputes all summaries and the table from the individual records. It
also checks the first ten series by fitting regressions directly by QR,
constructing parent sets without bit masks and recomputing admissibility
and recovery. It can run on the included results without rerunning the
full study.
