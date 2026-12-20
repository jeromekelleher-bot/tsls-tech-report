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
