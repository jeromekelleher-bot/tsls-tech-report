# Partial sc2ts benchmark archive

The experiment stopped on 19 December 2026 and was replaced by the
design in [PROTOCOL.md](../../PROTOCOL.md). These
aggregates preserve 246 paired query comparisons from 28 completed
batches. They are separate from the paper's earlier pilot and are
excluded from the manuscript figures.

| Input | Penalty | Completed / planned | Same log score | Same path |
| --- | ---: | ---: | ---: | ---: |
| Measured | 2 | 100 / 100 | 100 | 93 |
| Measured | 3 | 82 / 100 | 82 | 81 |
| Measured | 4 | 42 / 100 | 42 | 42 |
| Synthetic mosaics | 4 | 22 / 100 | 22 | 22 |

The measured runs (`wgs`) used prefixes of the same ordered set of
100 haplotypes. Only the first 42 have results at all three penalties.
The synthetic controls (`recombinant`) joined two source sequences at
the midpoint of the retained sites. Their label denotes the synthetic
construction. Keep these controls separate from measured haplotypes.
The earlier three penalty-3 controls are excluded.

## Reading the files

- [summary.csv](summary.csv) gives counts and total seconds per condition,
  rounded to six decimal places for timings. Divide matching time by
  completed queries for a mean. Index construction is separate and
  repeated once per engine per batch.
- [batches.csv](batches.csv) records the zero-based offset, planned batch
  size and status for all 44 batches. Three were interrupted and 13 never
  started. None of those 16 batches contributed measurements.
- [matching.csv](matching.csv) contains two rows per completed job, one
  per engine. Sum `match_s` and `index_s` by engine. Count `queries`,
  `same_score` and `same_path` once per job. Agreement requires an
  absolute log-score difference at most 1e-8 or identical segment
  starts and parent IDs, respectively.
- [timings.csv](timings.csv) records whole-process costs for both engines
  together, including input loading. Start and finish are Unix timestamps,
  elapsed and CPU times are seconds, and peak RSS is in MiB. Each batch
  ran pinned to a single core under concurrent load. The workers field
  gives the configured ceiling.

## Provenance

The comparison used the Viridian v2.3 ARG (3,423,603 nodes and 29,565
retained sites), mismatch probability 0.0125, tsinfer 0.5.1 and tsls
revision `c3bcc601dea2d000507b11c117b9190e15c65b78`.
The measured selection used up to 128 absent IDs per alignment chunk.
The mosaic selection used up to 256 to obtain enough eligible triplets.
Both used the same eight chunks, 99% call threshold and seed 2026.

The tables come from [checkpoint 78fdba9](https://github.com/jeromekelleher-bot/tsls-tech-report/commit/78fdba99de04d77a58555be536d316a46a291390)
in PR #5. The ledger is the checkpoint's sc2ts.csv. The matching and
timing tables retain only sc2ts jobs and omit empty timing columns.
The summary groups completed jobs by input and penalty.

The 20 December memory update uses the original completed batches.
The per-engine traceback columns report mean and maximum allocation
in MiB across the completed queries. The ratio divides the tsinfer
mean by the tsls mean. See the [calculation](../pinned/README.md#traceback-memory).
The archive remains separate from the replacement viral experiment.
