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
for failures and provenance gaps. The scheduler writes data/work/schedule.log
and per-stage records under data/work/expanded. Check actual stage markers
and the remote before resuming. Publish only validated aggregate results.

### Stopped for VM handoff • 19 December 2026, 10:52 UTC

The user requested a stop. No report process or automatic restart is active.
Wait for the user's restart instruction. The queue stopped during Canadian
10,000-donor dense phasing. About 22 minutes of partial computation were
discarded. The new cohort series already contains all 65 compatible completed
stages. Its 381 outstanding stages include the interrupted solve, Beagle
and paired scoring in that order. No need to rerun the migration.

**Preserve the disk or transfer the entire ignored data/ tree (79 GiB)
privately before decommissioning this VM.** Git contains the code, aggregate
CSVs and input manifest. Raw inputs, checkpoints, local historical extension
and transfer checksums are on disk only. Keep the same relative paths.
The active series directory is recorded in data/work/handoff/series and is

    data/work/expanded/4a0aff12401ce288597fbf4f777a1bf5da73c0c051d8213e6513d3a55699c4753.12.3

The old 810f849e series is historical. Never run the original start.sh,
production.sh, auto-stage or adopt.py scripts. They include superseded
jobs or migration steps. Resume from the tracked scheduler.

### On the larger host

1. Check out the latest run-checkpoints branch from origin. Read AGENTS.md
   and PROTOCOL.md. Check for any later checkpoints before using the counts
   below. Use the existing Python 3.12.3 environment or restore it with uv.
   Keep the isolated tsinfer 0.5.1 extension. Confirm the inputs and state
   from the project root before changing any workers.

```sh
sha256sum -c inputs.sha256
echo '2b7f2b5493e3a590c0fefaa7fa1d50886d04db0128ab8d2f9695ca0d5d54d136  data/work/handoff/resume.sha256' | sha256sum -c -
sha256sum -c data/work/handoff/resume.sha256
uv sync --locked --extra legacy --python 3.12.3
PYTHONPATH=data/tsinfer051 make test
uv run --locked --extra legacy python src/schedule.py --dry-run
uv run --locked --extra legacy python src/schedule.py --collect-only
git diff --exit-code -- plot_data/
```

2. Confirm that collect-only printed the exact directory above and it
   contains 65 .done files. An empty directory can also give a clean diff.
   Investigate a different fingerprint before running anything. Recheck
   Python patch version, extension binary, worker hashes, manifest and lock.
   Preserve this snapshot when migrating caches.
3. Check actual CPU, memory, disk and systemd user scopes. The scheduler
   still serialises jobs with a lock and caps each at 12 GiB. A larger VM
   alone will not parallelise the series. Before aiming at the three-day
   target, plan bounded concurrency, memory budgets and a separate timing
   policy. Keep one writer for aggregate CSVs. Record host, contention and
   any changes to timing conditions. Do not mix timings from different
   hosts into an unlabelled curve. Check prior sparse NAM failures.
4. Once authorised, the existing serial command in EXPANDED.md can resume
   from the first missing stage. For a single new stage use the following
   command. It does not publish to GitHub.

```sh
uv run --locked --extra legacy python -u src/schedule.py --limit 1
```

5. Restore periodic commits and pushes of reviewed compact results to
   origin/run-checkpoints on PR 4. Keep raw data private. Save a fresh
   handoff after resuming and record changes in the issue log.

Keep the dedicated rice imputation figure out of the default build until
both methods have evaluated the paired cohort on all four arms. The
`rice` plot command checks for these cells. Restore the rice part of the
matching figure after both engines complete paired comparisons. Review
the new 100,000-site joint contrasts before replacing the short HDRA
table. Do not mix the 10,000-site measurements with longer intervals.
