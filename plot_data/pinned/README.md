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
