# Pinned benchmark checkpoints

These provisional results cover completed stages on the 48-core VM.
The scheduler pins each process tree to one core with up to 46 concurrent
workers. The main manuscript uses separate, reviewed inputs.

- timings.csv records one row per successful stage. Start and finish are
  Unix timestamps. Scoring is excluded from inference costs.
- quality.csv separates method, rank, interval, observed input, scoring
  group and frequency stratum. The 41-accession group rescores predictions.
- matching.csv reports per-engine sums of query time for each replay batch.
  The agreement counts describe the same paired queries in both rows.
  Count them once. Index setup is separate.
- failures.csv lists attempts still lacking a successful checkpoint.
  A retry may be active. A missing result is never a zero.

See [the protocol](../../PROTOCOL.md) for cohort and method definitions.

## Archived sc2ts experiment

The user stopped this design on 19 December pending redesign. The
sc2ts.csv ledger records 28 completed batches, three interrupted and
13 cancelled before launch. Offsets are zero-based. The 246 completed
comparisons remain in matching.csv and their stage costs in timings.csv.
The measured inputs recur across penalties. The penalty-4 mosaics are
separate. Only complete batches wrote results. Interrupted stages do
not count as failures or completed observations.

See [DRAFTS.md](../../DRAFTS.md) for the draft figures and the derived CSVs.

## Traceback memory

Each engine reports `matcher_bytes` after recovering a query's path.
In [matching.csv](matching.csv), `traceback_mib_mean` and
`traceback_mib_max` give the arithmetic mean and largest reported
allocation across queries in that batch, in MiB (2²⁰ bytes).

In [derived/rice_matching.csv](derived/rice_matching.csv), the
`tsinfer_` and `tsls_` columns combine the same paired queries.
Weight batch means by query count and take the largest batch maximum.
`traceback_ratio` divides the tsinfer mean by the tsls mean. A value
of 12 means tsinfer allocated 12 times as much traceback memory per
query on average. Pending cells have empty memory fields. The process
peak RSS in timings.csv includes both engines and data preparation.
The replacement viral study reports its own per-engine traceback and
RSS statistics in [budgets/summary.csv](../budgets/summary.csv).

## Variation across matching queries

[matching_spread.csv](matching_spread.csv) gives one row per rice arm,
input, map, mismatch probability and engine. Use `s_per_query` for
matching seconds excluding indexing and `traceback_mib` for the
matcher's reported allocation. Each metric has `_mean`, `_min`,
`_q25`, `_median`, `_q75`, `_max` and `_sd` columns. Quartiles use
linear interpolation at the fractional rank (n − 1) p. Standard
deviations use n − 1 degrees of freedom and are blank for a singleton.
These are descriptive statistics over individual queries under concurrent
load. Compute them from the completed query rows pooled across batches.
Batch quartiles cannot be averaged to recover pooled quartiles.

The same spread fields are available by batch in matching.csv and
with engine prefixes in derived/rice_matching.csv. The existing time
columns without a suffix are means. In the two rice plots, vertical
lines at the small points span individual queries within the batch.
For the replacement viral study use ../budgets/summary.csv. The same
suffixes apply to wall_s, setup_s, traceback_mib and rss_peak_mib.

Canadian Viterbi has one timed batch per donor count. The derived
table records the number of haplotypes, seconds per haplotype including
input and indexing, and solve seconds per haplotype after indexing.
Peak MiB refers to the whole process. No individual timings or memory
counters were saved for this experiment. Prediction benchmarks also
have one cost observation per method and setting. Their accuracy
intervals do not quantify uncertainty in time or memory.
