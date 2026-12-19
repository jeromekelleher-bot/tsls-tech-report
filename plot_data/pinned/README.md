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
