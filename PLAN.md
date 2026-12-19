# Report plan • 19 December

## Question

How do time, memory and prediction quality change with reference size,
and what happens on inferred genealogies with measured array data?
Use one set of people per species. Change one aspect of the input at a
time. [PROTOCOL.md](PROTOCOL.md) defines the comparisons. [AGENTS.md](AGENTS.md)
defines the checks before starting work or publishing results.

## Study designs

| Question | Hold fixed | Change |
| --- | --- | --- |
| Canadian scaling | 50 diploids, chromosome 20, site order, allele coding, map, mask, algorithm and settings | Number of reference haplotypes |
| Rice prediction | 50 paired WGS/HDRA accessions, arm, interval, reference, settings, scoring sites | Which observations the method receives |
| Engine comparison | Identical reference, queries, observations and switch odds within each setting | Released tsinfer 0.5.1 versus tsls |
| Sensitivity | Same targets and data as the corresponding primary analysis | One specified parameter or scoring exclusion |

Run Viterbi on dense haplotypes, imputation on phased arrays, phasing
on dense genotypes with phase removed, and joint inference on unphased
arrays. In rice compare synthetic and measured arrays directly on the
same accessions. Keep viral matching separate. Threading, placement
and stochastic traceback are deferred. They have no jobs or report section.

## Execution and acceptance

1. **Validate once per cohort.** Check sample identity and order, paired
   homologues, donor exclusion, site order, allele labels and typed mask.
   Keep the existing Canadian subsets, inferred rice references, ancestor
   checkpoints, compressed donors, genetic maps and viral inputs.
2. **Carry forward compatible work.** Retain 50-diploid Canadian Viterbi
   through 1M and completed rank-four predictions. Finish phasing at 10K
   and all three prediction tasks at 100K. Retain the paired rice HDRA
   measurements, assay QC and viral comparisons. Keep the original PR 49
   reproduction solely as historical validation. Exclude all smaller
   target batches from figures, tables and interpretation.
3. **Replace changed inputs.** Recreate rice phased and unphased synthetic
   arrays and dense WGS from the paired accessions. Repeat prediction
   for both engines and the WGS and masked ancestor replays. Use the same
   target order across arms. Never mix donor or prototype tuning queries
   into a timing or accuracy series. Repeat Canadian rank two and eight
   sensitivity at 10, 1,000 and 10,000 donors with the same 50 diploids.
   Reuse rank four. No Beagle rank sweep.
4. **Order by cost.** Run quick input checks, short matched comparisons
   and inexpensive rank settings first. Finish each 100,000-site rice
   comparison before extending to whole arms. Stage larger replays and
   full-arm solves last. Record failures independently. Prior sparse NAM
   failures need memory diagnosis before scaling up. Do not silently
   replace a map, drop a target, or truncate a region to obtain a result.
5. **Score and report.** Pair by arm, interval, individual and method.
   Include the 41-accession sensitivity from existing predictions, plus
   within-method differences between measured and synthetic arrays.
   Check denominators and unresolved intervals. Label coverage and
   uncertainty in every caption. Audit every result against the CSVs.
   Keep Methods separate from Results. Build offline and run all fast tests.

## Handoff

Use branch `run-checkpoints` and [draft PR 4](https://github.com/jeromekelleher/tsls-tech-report/pull/4).
The earlier manuscript is frozen in PR 3. See [ISSUES.md](ISSUES.md)
for failures and provenance gaps. Publish only validated aggregate results.

### Parallel restart • 19 December 2026, 11:15 UTC

The user authorised restart and concurrent timing on pinned cores. The
48-core EPYC 9R14 VM has 369 GiB RAM and started with 204 GiB free disk.
The active systemd user service is `tsls-pinned`. User lingering is enabled.
It survives logout. After reboot check for active workers and restart
manually. Keep only one scheduler. Its log is data/work/pinned.log.
Read the active series path from data/work/handoff/pinned. Its aggregates/
directory holds provisional CSVs. The data, diagnostic scripts, checkpoints
and logs are VM-only. Preserve data/ privately on any subsequent migration.
Never use the old start.sh, production.sh, auto-stage or adopt.py.

- Both inputs.sha256 and data/work/handoff/resume.sha256 passed. The latter
  manifest matched 2b7f2b5493e3a590c0fefaa7fa1d50886d04db0128ab8d2f9695ca0d5d54d136.
  Python 3.12.3, the historical extension, cohort checks, original fingerprint
  and all 65 serial checkpoints matched. Serial collection reproduced plot_data/
  unchanged. data/work/handoff/series still points to this preserved series.
  No required data were lost from /tmp. Use data/work/scratch and the series
  scratch directory going forward.
- Remeasure the same 446 stages together for comparable scaling. The pinned
  series is separate from the inherited serial one. See EXPANDED.md for the
  resume command. The first job was 10K Canadian dense phasing. Verified
  live CPU affinity and byte-identical Canadian rank-four 10-donor tsls
  predictions for all three tasks. All 52 tests and a two-worker smoke
  comparison passed. No new manuscript results have been published.
- The coordinator restarted at 11:14:32 with --retry after preserving 39
  successful stages and checking all eight rice prefix caches. At 11:15
  there were at least 41 completed stages. The six old failure markers
  persist during their retries. See ISSUES.md. Do not retry other failures
  without diagnosis. Inspect data/work/diagnostics/gate.log and the two
  legacy probe pairs before interpreting sparse NAM performance.
- Next check the service, live assignments and completion markers, then
  review failed cells and paired aggregates. Check overlap and CPU/wall
  ratios before using elapsed time. Push reviewed aggregate checkpoints
  to origin/run-checkpoints. The queue does not push automatically.

```sh
systemctl --user status tsls-pinned --no-pager
tail data/work/pinned.log
root=$(cat data/work/handoff/pinned)
find "$root" -name '*.done' | wc -l
find "$root" \( -name '*.failed' -o -name '*.hold' \)
```

Keep the dedicated rice imputation figure out of the default build until
both methods have evaluated the paired cohort on all four arms. The
`rice` plot command checks for these cells. Restore the rice part of the
matching figure after both engines complete paired comparisons. Review
the new 100,000-site joint contrasts before replacing the short HDRA
table. Do not mix the 10,000-site measurements with longer intervals.

### First pinned aggregate • 19 December, 11:40 UTC

The independent checkpoint in plot_data/pinned/ covers Canadian 10, 100
and 1,000 donors only. It includes 33 stage timings and 90 primary quality
rows. All nine paired score files matched the previous VM byte for byte.
Keep these provisional CSVs separate from manuscript inputs while the
larger panels run. At 11:39 UTC 102 of 446 stages were complete.

### Manuscript editing checkpoint • 19 December, 11:49 UTC

PR 4 supports direct LaTeX editing without generated assets. A clean
offline make build produced six data figures, two tables and four labelled
rice placeholders for matching, phased imputation, dense phasing and
joint inference. Both builds resolved references. All 52 tests passed.
Keep paper.tex available for the user's parallel edits. Check upstream
and coordinate manuscript integration before replacing placeholders.
The pinned queue remains active with its own local aggregates. No new
timing rows entered the paper at this checkpoint.

### Live memory review • 19 December, 14:10 UTC

The 48-core VM now has no active diagnostic scopes. Sample RAM and
per-worker scope peaks every ten seconds in data/work/ram/ for 30 minutes.
At the first sample, 15 workers reserved 268 GiB, used 111 GiB in their
scopes and left 255 GiB available. Keep the 46-worker ceiling and use at
most 340 GiB of combined hard limits. Give the two failed sc2ts extensions
priority, preserving their previous logs and settings. The live handoff
must count existing workers against both RAM and CPU budgets. Do not
restart long-running solves. Keep one admission loop and a single writer
for the provisional aggregates.
