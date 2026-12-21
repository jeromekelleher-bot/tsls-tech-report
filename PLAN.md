# Report plan • 19 December

## Question

For the design report, lead with the inference problem on an existing ARG,
the package interface and the inference workflows. Present the empirical
results next, followed by the shared model and algorithms.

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
and stochastic traceback experiments are deferred. The outline describes
posterior path sampling alongside forward–backward inference.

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

[PR 4](https://github.com/jeromekelleher/tsls-tech-report/pull/4) is merged. See the latest checkpoint below.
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
  to the bot fork. Publication runs separately from the benchmark queue.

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

### Figure PRs • 19 December, 12:00 UTC

PR 4 merged at 7c138e8. The benchmark process continues in its original
checkout. Use separate worktrees to preserve the running worker sources
and the author's parallel paper edits. Keep shared provisional aggregates
on the pinned-results branch. Use a focused PR for each complete figure,
combining closely related results when practical. Include the figure in
the PR, update the manuscript with its source CSVs and leave merging to
the author. Never combine serial and pinned points on a scaling curve.

The first post-merge check found 120 completed stages. Canadian Viterbi
had five of six panels. Wait for 1M before updating the figure. The six
rice retry markers remain visible until successful completion. The
first two 2L dense WGS constant-map triplets agreed in score but differed
in path for all three queries at each mismatch. These are partial batches.

[Draft PR 5](https://github.com/jeromekelleher/tsls-tech-report/pull/5)
contains the shared checkpoint. The VM user timer tsls-results.timer
runs at each hour and half hour. The first service run pushed 125 stages.
It checks the fixed series and completion markers, updates aggregates and
checks complete panel and query sets for the nine benchmark figure drafts.
The unchanged assay QC figure has no new jobs. The four rice NAM probe
pairs passed and all diagnostic holds were released.

Keep the root checkout at 7591952 during the active run. The checkpoint
worktree lives at data/work/results-pr. The publication scripts, preview
renders and timer.log live under data/work/publish on the VM. Back up
the two tsls-results user unit files as well as data/ before migration.
Check the timer journal for errors and review the draft figures, timings,
source tables and any conflicts with author edits before merging. The
publisher never merges. Incomplete panels stay out of manuscript updates.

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

At 14:15 UTC tsls-admission took over new launches while tsls-pinned
continued to wait for its 14 active jobs. The transfer preserves worker
PIDs, pins, limits and stage output paths. The old process sees .hold
markers for all pending jobs and cannot start them. These markers are
owned by the transfer, distinct from the earlier NAM checks. Do not
remove them during the handoff. The admission process uses commit
366f997 on the bot's pinned-memory branch. Keep data/work/ram-pr
and data/work/ram/ in place. The VM-only transfer script bridge.py
reads the previous worker scopes and writes data/work/ram/admission.log.
Its initial manifest is inherited.json. PR 5 reads successful .done
records directly throughout. The old process remains the only local
CSV collector until it exits. The new one then takes the series lock,
clears its own holds and refreshes the local CSVs.

Before any manual recovery, check both services and all worker scopes.
If the VM reboots, confirm all are gone before clearing only the holds
labelled “tsls-pinned drain 19 December 2026” and resuming from the
verified series. Recheck failures before retry. Neither the timed
worker code nor the series fingerprint changed.

### Viridian controls on 19 December

Use 100 measured haplotypes at each of k = 2, 3 and 4. Replace the
three k = 3 mosaics with 100 at k = 4, including a new first batch.
The 456 current stages comprise 445 retained jobs and 11 control
batches. The old control is historical only. The measured candidate
pool cannot supply 100 triplets. Doubling the per-chunk candidate
limit just for controls gave 355 eligible genomes. Verified 100
distinct measured IDs, 200 distinct source IDs and an identical
first three controls between the new pilot and full selection.
Use a separate worker fingerprint for these controls. Budget 28 GiB
and one pinned core for one batch at a time within the shared limits.

The live 445-job subset keeps its original worker code and series
(data/work/handoff/pinned). The fixed control slot uses commit
03cce8b archived in data/work/controls with locally linked inputs.
The path in data/work/handoff/mosaics points to its separate series.
The tsls-mosaics service runs data/work/ram/mosaics.py, waiting for the
main pool to drain to 312 GiB before using CPU 39 and 28 GiB. CPU 39
is outside that pool. The service restores the 340 GiB budget on
completion. Check mosaics.log, budget and active scopes before recovery.
The 30-minute publisher checks both series fingerprints, filters out
the old penalty-3 pilot and verifies ordered columns for both engines
against data/work/ram/expected.json. Keep that file private. The main
series' local collector alone cannot reconstruct the combined results.
Use data/work/publish/checkpoint.py with the publisher environment.
A clean run using the revised schedule includes all four conditions.

At 14:40 UTC on 19 December, 232 of 456 stages had completed with no
outstanding failures. Both measured retries succeeded. Measured counts
at penalties 2, 3 and 4 were 100, 22 and 12 respectively. The first
three penalty-4 mosaics passed ordered source checks. The next nine
started at 14:37 UTC. Continue all three unfinished chains. Wait for
all four conditions before opening the matching figure PR. Canadian
imputation through 100,000 donors is in PR 11 with its preview.

The 181 host samples at 10-second intervals from 14:10:27 to 14:40:27
UTC gave mean RAM usage of 124.55 GiB and peak usage of 143.88 GiB
out of 369.77 GiB. No additional memory stalls or OOM kills occurred.
Peak concurrency rose from 15 to 17. At the end 16 workers had
334 GiB of combined limits. Keep the 340 GiB ceiling. Local
data/work/ram/report.py counts the separate control slot alongside
the main series in samples.csv. The host totals include both throughout.

### Issue 12, 19 December
The user requested the copying-model study. Keep the 456-stage queue
and its frozen worker files intact. Use a separate fingerprint and
verify the seven saved imputation baselines before reusing them.
Existing nominal runs suggest about 9 CPU hours plus scoring and
posterior diagnostics. Reserve CPU 47 outside both existing pools,
with a 12 GiB cap in addition to the 340 GiB ceiling for those pools.
This leaves over 17 GiB for the host even at simultaneous hard caps.

For issue 12, use the separate model schedule with --models-from
pointing to the original pinned series and --model-cpu 47. The 102
stages comprise 34 imputation evaluations (including three rescores),
30 dense Viterbi runs and 38 posterior diagnostics. The latter follow
the main grid because they may dominate time and memory. Holding
both full compressed matrices exceeded 12 GiB on a 10,000-donor
single-query test. Sequential extraction succeeded at about 9.8 GiB
peak for that query. Keep any failing settings visible for review.

The tsls-models service started at 14:51 UTC on CPU 47 using the
66757fa archive in data/work/models. Its private input files are
hard links to the verified originals with a separate rice cache.
The service command is in data/work/ram/start-models.sh, its log
in data/work/ram/models.log and its series path in data/work/handoff/models.
The first nominal Canadian rescore reproduced the original RMSE,
centred r-squared and bootstrap intervals exactly. Viterbi recorded
70,767 parent changes versus 70,806 segment boundaries at 100 donors
with nominal conserving transitions. Keep those definitions distinct.

The publisher checks the model fingerprint and all reused scores and
checkpoints aggregate CSVs under plot_data/pinned/models in PR 5.
The VM-only model_figure.py and model_plot.txt in data/work/publish
prepare the Canadian figure PR when all 30 accuracy and path cells
are ready. The template built offline with fixture data only. Review
the actual curves at that point. Review the four paired rice contrasts
and diagnostic tables as they finish and integrate them separately.
Do not infer model effects from partial results.

### Higher utilisation on 19 December

At 15:23 UTC the machine had 16 active jobs, 260 GiB available and
348 GiB of worker limits. Drain tsls-models using labelled holds and
transfer its exclusive lock to src/model_pool.py. Keep the original
worker archive and series. Main queue jobs still take the first free
cores in scheduler order. Of the unfinished main jobs only two have
caps below 16 GiB (both 6 GiB). Even 23 jobs require at least 348 GiB,
above that pool's 340 GiB maximum. Reserve model cores outside its
first 22 cores, excluding all inherited pins and the mosaic core.
Do not start a second model scheduler.

The original tsls-models service drained after 28 successful stages.
At 15:26 UTC tsls-model-pool started the remaining 74 with the
8655429 launcher copied into the existing 66757fa worker archive.
Use data/work/ram/start-pool.sh and pool.log on this VM. The
transfer holds have been cleared. The publisher accepts both the
original CPU 47 results and records from the 20 reserved model cores.
At 15:27 UTC 35 distinct workers averaged 99.6% CPU each over ten
seconds and host RAM usage was 130 GiB. Keep an eye on the heavier
posterior stages. The tsls-utilisation service samples every ten
seconds into data/work/ram/utilisation.csv for up to 24 hours.

### Stop sc2ts pending redesign, 19 December at 16:09 UTC

The user cancelled remaining sc2ts work. The measured penalty 2, 3
and 4 runs completed 100, 82 and 42 queries. The penalty-4 mosaic
run completed 22. These 28 batches remain in PR 5. The three
interrupted batches and 13 unstarted batches are listed in
plot_data/pinned/sc2ts.csv. No partly executed batch wrote query rows.
No additional sc2ts figure or retry is scheduled. There are now 412
active primary stages in total plus 102 model stages.

On the VM the checksum-verified private archive is under
data/work/archive/sc2ts-20261219-1609. It includes the earlier retired
pilot separately from the counted runs. Keep the two original worker
series and data/work/ram/expected.json intact for checkpoint verification.
The two measured chains are blocked on the cancelled jobs and the
mosaic launcher is disabled. Preserve the cancellation holds. Never
restart the old queue with --retry. The admission budget returned to
340 GiB. CPU 8 and 16 moved straight to rice jobs. The publisher validates
the archived completions against the ledger, excludes them from active
counts and skips the viral figure. Keep rice matching enabled.

### Formal properties • 19 December

The user asked for Lean proofs of basic properties of the model and of
the rank-limited approximation as part of the report. The code is in
lean/ on bot branch `lean-model`, with a subsection and a table in
Methods. All proofs build without `sorry` or extra axioms. The scope is
the model only, with no claim about tsls. The user then asked for Viterbi
pruning and its use in sc2ts (main at 1d9c450), and for the backward pass
over phase histories and the phase decision. A third request added path
cost, breakpoints, unobserved sites, known phase and path sampling. A
fourth added a bound on the error of limited rank, summed over genotypes
from the model. The mean over sequences with a link to phase needs division by
their probability. The bound includes an interaction term that needs the exact
passes. Not covered: a bound for one particular target, and how scores are
shared along the tree, which needs tree structure in the Lean model. Next the user reviews the statements in the table.

### Checkpoints after PR 5 • 19 December

PRs 5, 10, 15 and 16 are merged. Continue aggregate checkpoints on
pinned-results-2, branched from upstream/main at b62e01f. At 16:25 UTC
225 of 412 active primary stages and 82 of 102 model stages had completed.
The separate sc2ts archive remains closed. The new checkpoint includes
rice 3L imputation and six Canadian posterior diagnostics. The 2R
conserving imputation failure remains listed in plot_data/pinned/models.
Inspect its logs before retrying. The existing series paths and worker
checkouts are unchanged.

### Replacement sc2ts experiment • 19 December

The user replaced the cancelled design because it did not reflect the
savings that sc2ts gets from pruning. The new one starts from recent samples
in the ARG, adds a known number of mutations and matches at k = 4 with
thresholds for 1, 2 and 3 mismatches and none. The user asked for the starting
sequences to come from the alignment, to keep realistic missingness, and for
no synthetic recombinants. See PROTOCOL.md for the design and VITERBI.md
for the commands.

The code is src/budgets.py on bot branch `sc2ts-protocol` (PR 18). It
leaves src/viterbi.py unchanged, so the active queue's fingerprint
does not change. The unit tests pass, and sample selection was checked on the
v2.2 ARG. The alignment reader has only run on a small fixture, and neither
engine has run on a real ARG with this code. No results exist yet.

The user listed eight mutation levels with 10 haplotypes each and a total
of 100. The eight levels give 80, which is what the code uses. Any extra
levels must be added to LEVELS before `prepare`, with the protocol.

The user left scheduling to the worker. Next run `prepare` there, check its
report, then run batch 0 of each engine before the rest. The holds on the
old sc2ts queue stay in place. The figure and the report's viral matching
text wait for complete results.

### Replacement sc2ts execution, 19 December

Verified both input hashes and prepared 80 distinct samples in ten
balanced batches. Of 3,947 recent samples, none of the first 80 needed
redrawing. The missing site counts ranged from 29 to 5,029 (median 307).
Verified source calls, positions, mutation counts and missing masks
against the v2.3 ARG and alignment. The private worktree is
data/work/budget-run and its data/work/budgets directory holds the
queries and preparation log. Use CPUs 39 and 47 for batch 0 with
28 GiB each. Check both before admitting additional jobs. Use a
common lock and rotated order as specified in PROTOCOL.md.

### Replacement sc2ts queue at 17:09 UTC

PR 17 includes the rotated order and peak lock at 15dbf22. Both
batch-zero jobs launched at 17:03. The tsls pilot completed 32 matches
in 77.41 s with maximum per-match peak RSS of 1,871 MiB. The release
pilot is running. The tsls-budget-admission service waits for both,
checks exact scores without pruning and optimality within each budget,
then admits the remaining 18 jobs on CPUs 39, 47 and 13. These CPUs
are outside both live pools' allocated sets. CPU 13 was an inherited
pin and is now free beyond the main pool's first 22 cores. Keep the
pool reservation at most 80 GiB and allow 128 GiB available beyond
the reservation. New launches are separated by 20 seconds.

The VM-only coordinator.py, worker.py, logs and local summary are in
data/work/budget-run/data/work/budgets. The preparation and batch files
stay private. The original 246 archived comparisons remain untouched.
The publisher checks the completion marker, 20 jobs, 64 strata and
paired counts before building a separate figure-budgets draft PR.
Its budget_figure.py and budget_plot.txt passed a fixture build. Verify
the real figure and manuscript once complete.

The 2R copying-model imputation attempt exhausted its 8 GiB cgroup.
The tsls-retry2r service waits on the existing model pool lock for a
single 16 GiB retry on CPU 15. The first logs and journal are retained
in data/work/ram/2r-first. Check retry2r.log and keep failures visible.

### Adaptive primary queue • 19 December

Use the adaptive policy in src/admission.py for new primary starts.
The VM controller in data/work/ram/adaptive.py uses the frozen scheduler
and original series. Keep data/work/ram/budget at zero while it owns
admissions. The previous two coordinators finish their own jobs and
retain their locks and transfer markers. Never restart those launchers
alongside the adaptive controller. Inspect adaptive.log, utilisation.csv
and the worker receipts before resuming. Exclude all retired sc2ts jobs.

At 17:15 UTC tsls-adaptive took over with 228 of 412 stages complete.
All 14 inherited pins remained live. Seven new rice matching jobs
brought the host to 27 workers at 17:17, including five model workers
and the release pilot. Memory pressure and OOM counters were unchanged.
Use data/work/ram/check-active.py with the ram/env environment to check
current capacity. The VM-only transfer snapshots are in ram/transfer-*.json.
Leave tsls-results.timer active for half-hourly aggregate checkpoints.

### Lower first limits • 19 December

The next primary controller uses src/admission.py for initial limits
and OOM escalation. Check the VM attempt archive under data/work/ram
for original logs and scope evidence. Keep existing solves running and
use only successful receipts for the aggregates. No earlier stage needs
a rerun. Check both memory pressure and progress in the other two pools
as the new jobs reach their peaks.

At 19:00 UTC tsls-tight took over primary admission. This supersedes
the earlier zero-budget instruction. Keep data/work/ram/budget at 1,
below every bridge job limit. This trips the old tsls-adaptive guard
so it waits for its worker threads and eventually exits with an
assertion. Do not restart it. All 20 primary workers retained their
pins. The new controller started three WGS replays at 16, 16 and
20 GiB. See data/work/ram/tight.py, tight_policy.py (from 1b5367c),
tight.log and first-attempts/. Create tight.pause there to pause starts.
The 19:00 publisher rejected a misplaced test marker. After moving the
three verified fixture files to ram/retry-fixture the rerun pushed
8db5e4c. Check the separate model and viral admission gates if host
availability stays below 152 GiB. Their queues may wait for RAM as the
new rice jobs grow.

### 20 December • 13:42 UTC

344 primary stages complete. The Canadian runs are finished. The
remaining primary work comprises 52 rice matching batches and 16 rice
solve, score and contrast stages. Both viral engines finished all 640
matches combined and PR 23 has the figure. PRs 21 and 22 cover joint
inference and dense phasing through 100,000 donors. The 2R imputation
retry succeeded. The model pool finished with 94 successes and eight
confirmed rice posterior OOMs. Run src/retry_posterior.py against the
frozen model checkout. Check data/work/ram/posterior.log and preserve
posterior-first/ evidence. Keep the primary controller running.

### Draft figures and checkpoint handoff • 20 December

PR 17 freezes the aggregates at 965cc94 for review. DRAFTS.md describes
the 13-page draft and three derived tables. Run `make drafts` to refresh
them. The manuscript now includes the partial rice matching panel,
marked as a draft. Update its text and caption as batches finish.
The VM publisher waits for PR 17 to merge, then branches from the
fetched upstream main and collects all subsequent receipts in the next
checkpoint PR. It regenerates plot_data/pinned/derived with each update.
The active VM services are tsls-tight, tsls-posterior, tsls-monitor20
and tsls-results.timer. Check posterior.log and utilisation20.csv in
data/work/ram. No benchmark inputs or worker code changed for the draft.

### Matching memory • 20 December

After PR 17 merged, pinned-results-3 branched from upstream 96cf3b9.
The first checkpoint covers 350 main stages and 94 model stages.
The publisher applies src/matching_summary.py to each engine's recorded
matcher_bytes. The VM copy is in data/work/publish. The independent
check in data/work/ram/check-memory.py compared 3,050 measurements
against the batch and condition aggregates. No additional runs were
needed. The next checkpoint should retain these fields and check
the coverage of the partial rice matching figure against its caption.

### Rice HMM parameters • 20 December

The user confirmed that the constant-rate and 1e-8 comparisons stay on 2L.
Do not schedule them on 2R, 3L or 3R. The rice-parameters figure shows
their effect on matching time and traceback memory. Three of its 12 cells
are partial: masked WGS at both NAM settings and HDRA with NAM and 1e-8.
Update its text and counts as those batches finish.

### Figure 3 holds and posterior pool • 20 December, 16:27 UTC

The user suspended unstarted primary matching extensions. The VM list
data/work/ram/figure3-held.json identifies the 33 .hold files. Preserve
them. The 379 stages in src/schedule.py exclude exactly those jobs.
The seven running batches bring the paired count from 616 to 684 if
successful. Keep the 2L sensitivities, 2R phasing and 2R joint jobs.
The frozen tsls-tight controller may remain idle on held jobs after
all 379 receipts arrive. The publisher checks 379 primary and 102 model
receipts and all 20 viral batches before retiring its timer.

The original 2L conserving retry continues on CPU 15. The first 2L
worker peaked at 54.2 GiB. The tsls-parallel-posterior service started
the tree_nodes retry on CPU 23 at 16:29 UTC. The serial process checks
a transfer hold before its next job and will exit at that assertion.
The new controller then acquires models.lock and removes only its own
transfer hold. Check data/work/ram/parallel-posterior.log for the
handoff, utilisation20.csv for memory and posterior-first/ for attempts.
Never restart the serial launcher. A failed retry remains visible.

### Query variation • 20 December

PR 32 starts from upstream cf1b4f1. The VM publisher regenerates
plot_data/pinned/matching_spread.csv and the batch ranges from the saved
paired queries using src/matching_summary.py. Keep the copy under
data/work/publish in sync. The two rice plots show the range over
all completed queries. The replacement sc2ts study also has quartiles and sample SDs.
The Canadian and prediction panels retain one timed batch per setting.
No production repeat was launched. A local two-query counter check on
the 10-donor panel is excluded from all summaries. Continue the existing
queue and the 33 Figure 3 holds.

### Design-report outline • 21 December

[paper.tex](paper.tex) is the author-note skeleton for narrative review.
The original manuscript is available as `paper.tex` at upstream c07f7f5.
Figure 9 keeps its number and appears with Section 5.4,
after the diploid results. Appendix A retains the complete formal statements,
assumptions and theorem inventory. Appendix B holds the frequency tables.

All measurements are inherited. The million-donor anchor uses batch wall
time and peak RSS in plot_data/viterbi/timings.csv. Figure 3 uses the 684
completed pairs in plot_data/pinned/derived/rice_matching.csv. The 2L
worked-example contrast uses the paired 100,000-site row in
plot_data/pinned/contrasts.csv. The centromere interpretation and individual
count come from the original manuscript. No individual-level predictions
were reanalysed. The 33 matching extensions remain held.

Checked the API against the frozen source at c3bcc60 and ran the two printed
examples on a three-site fixture. Both manuscripts compiled. Compared
the figure and table environments, numbering, formal appendix, source links
and cited keys against the original. Inspected the PDF and checked the final
LaTeX log for unresolved references and layout warnings. All 123 tests passed
with the isolated tsinfer 0.5.1 comparator available. The PDFs, rendered
review pages and comparator installation are local build products. This pass
launched no benchmark jobs. Next step is author review of the skeleton
before drafting prose.

### Model and algorithms draft • 21 December

Section 3 now derives the copying recursions and cites their exact-arithmetic
properties where they affect interpretation. Appendix A has eleven
propositions and one corollary. Its lookup table retains all 36 original
declaration entries. No scientific settings, benchmark results or Lean
statements changed. The next step is author review of this prose.

The PDF, rendered review pages and build logs are local products. The full
Python suite passed (123 tests with the isolated historical comparator).
Verified the unchanged inventory and all main-text proposition references
against the source, and inspected the typeset equations and proof references.
This manuscript pass used existing results and launched no benchmarks.
Built the project with Lean 4.36.0 and the pinned Mathlib revision.
Lean resolved all 47 distinct declarations cited in the proof references.
Evaluating the four-donor example confirmed that rank four reverses the
second-link call. The build emitted module-system import warnings in
ArgLS/Chain.lean. Verification logs are in data/section3-*.log.

### PR 36 review • 21 December

Section 3 now specifies the label assignment at every heterozygote, how
each pair of histories merges at the rank cap, and why backward merge
weights sum over active donors. Proposition A.12 uses the existing Lean
bound for all three copying models. It defines the two directional losses
and their interaction before giving the weighted total and conditional mean.
The rank-four phase reversal now has a named Lean proof.

Rebuilt the manuscript and Lean project, checked the rendered equations and
cross-references, and ran all 123 Python tests. The proof inventory retains
all 36 entries. Logs and rendered pages are local under data/pr36-review-*.
No benchmarks were run. The updated draft is ready for review on PR 36.

### Evaluation Methods draft • 21 December

Drafted Section 7 on the evaluation-methods branch from upstream main after
PR 36. Nine subsections cover the target panels, experiments and scoring.
Results now refers back to the experiment-specific methods. The draft
cites all 14 results figures, the measured-rice pilot table and the two
appendix frequency tables. It uses the committed measurements and the
existing protocol. The rice matching text retains 684 of 1,000 planned
query pairs and the rice prediction text distinguishes the two window sizes.

Rebuilt the manuscript, checked pages 20–23 and the references, and ran
all 123 Python tests with the isolated 0.5.1 extension. No experiments were
scheduled or reproduced in this pass. The build, review images and test
log are local under data/eval-methods-*. Next action is manuscript review.

### Evaluation Methods revision • 21 December

Revised Section 7 on PR 37 for an expert reader, reducing the text by
about half. Each experiment describes its inputs, comparison and outcomes.
The protocol retains the reproducibility details. All 14 figure references
resolve. Checked the revised PDF on pages 20–22 and ran all 123 Python
tests. This prose revision used existing measurements. Next action is review
of the shorter draft on PR 37.

### PR 37 review • 21 December

Revised the evaluation Methods and rice captions to specify model settings,
paired query prefixes, eligible sites and phase links, timing conditions,
and the basis for the 41-accession rescore. Rebuilt the tables from the
committed data and confirmed Table 1 displays four arms at both n=50 and
n=41. Checked all figure references and the rendered Methods. All 123 tests
passed. No benchmarks were run. Review logs and page images are local under
data/pr37-*. Section 5.3 now has an author note for the later account of the
Canadian rank-two and rank-eight comparisons against rank four. The next
manuscript pass can fill it from the committed rank-specific results.

### Methods scope • 21 December

Section 7 now confines the copying-model comparison to the two Canadian
panels shown in Figure 9 and the rice contrast discussed in Results. The
41-accession rescore is described with the measured-array result in Table 1.
The rank sensitivity author note in Section 5.3 remains for the next prose
pass. Rebuilt the manuscript and ran all 123 tests.

### Results draft and final prediction figures • 21 December

[PR 41](https://github.com/jeromekelleher/tsls-tech-report/pull/41)
contains the assembled Results draft from upstream main at c04564e.
The three focused reviews cover the matched Canadian frequency comparison
([PR 38](https://github.com/jeromekelleher/tsls-tech-report/pull/38)),
whole-arm rice predictions and tables
([PR 39](https://github.com/jeromekelleher/tsls-tech-report/pull/39)),
and the nine Canadian dense-phasing rank configurations
([PR 40](https://github.com/jeromekelleher/tsls-tech-report/pull/40)).
The review PRs contain previews. The compiled manuscript and six figure
previews are on the bot fork's preview-results-21dec branch.

All measurements are inherited. The audit compared the rice figure CSVs
field by field with the final pinned checkpoint, checked Canadian phased
and joint site and carrier counts by frequency class, and joined the nine
phasing accuracy rows to their single batch wall times. The measured-array
contrasts are within-method, measured minus synthetic. Table 1 instead
uses paired between-method intervals on measured calls. The 41-accession
rows rescore existing predictions. The Canadian gap coordinates and the
29 of 50 count come from the earlier manuscript at c07f7f5. Cohort and
mask identity follow the pinned runner's ordered-input checks. Individual
genotypes and predictions were not reanalysed.

Built the paper and figure bundle, inspected the changed figures and tables,
checked the LaTeX references and log, and ran all 123 tests with the isolated
historical comparator. The source-row audit, renderings and verification
logs remain local under data/results-*. No benchmark jobs were launched.
Figure 3 retains the 684 completed pairs out of 1,000 planned and the 33
extensions remain held. Next action is author review of the assembled draft.

### PR 41 review • 21 December

Rebased the integration draft on upstream f223023 after the three focused
figure PRs landed. The Results now give the Canadian diploid and whole-arm
rice costs, distinguish the centromeric ambiguity from the rank comparison,
and state the limits of pruning and rate selection. The masking comparison
uses identical WGS and synthetic-array query prefixes within each arm and
engine. Figure 3 still shows all 684 completed pairs out of 1,000 planned.

The 29-of-50 count at 100,000 donors is an inherited aggregate from the
saved-phase audit at e4b057f. Its source and the corresponding joint counts
are documented in DRAFTS.md and plot_data/phasing/centromere.csv. No
individual predictions were available for a fresh recount. Rechecked the
paired dosage interval, timing units, peak RSS and rank-specific intervals
against the committed measurements. The new tests exercise missing,
duplicate and wrong-interval cells in all three primary rice prediction
plots. All 132 tests passed and the reference and layout checks passed.
The review PDF and updated rice plot are on the preview-results-21dec
branch. The audit logs and page renderings remain local under data/pr41-*.
No benchmark jobs were launched. Next action is review of the revised PR.

### Results roadmap • 21 December

PR 41 opens Section 5 with a paragraph linking the five comparisons to
their main findings. Checked all five references and the rendered opening
on page 6. The full suite passed (132 tests). The build log and review
page are local under data/pr41-roadmap*. Next action is author review.

The revised opening leads with the cost of matching rice samples to
ancestors and explains why imputation and phase continuity pose different
problems. Checked speed and traceback ratios against the arm, assay and map
rows in plot_data/pinned/derived/rice_matching.csv. The sixfold result is
the 2L constant-rate sensitivity. Section 5.1 reports the larger synthetic
array speedup separately. The paper builds, page 6 was inspected, and all
132 tests passed. The review build products are local under data/pr41-roadmap-context*.

PR 41 now uses the article class defaults for figure and table placement.
Floats can cross subsection and appendix boundaries. Rebuilt the PDF,
checked all 15 figure and four table labels, inspected the rendered pages
and ran all 132 tests. Review files are local under data/pr41-floats-*.

Section 5.1 now presents the rice sample-matching comparison and its 2L
sensitivity first, followed by sc2ts pruning and Canadian reference-panel
scaling. Their manuscript figures are now 1 through 4 in that order.
Earlier handoffs refer to the rice matching experiment by its former
figure number, 3. Verified the rendered sequence and cross-references,
checked the committed measurements and ran all 132 tests. The PDF preview
is linked on PR 41. Review files are local under data/pr41-order*.

Shortened all 15 figure captions on PR 41. Both rice matching captions
refer to Section 7.4 for query counts. Methods records the planned 100
dense and 100 synthetic queries per arm, 50 measured HDRA queries and
the time and memory demands of tsinfer 0.5.1 that limited completion.
Checked the rendered figures, Methods and references. All 132 tests passed.
The audit logs and rendered pages are local under data/pr41-captions*.

The four-arm rice matching plot now appears after the references in
Supplementary Data as Figure S1. The rice 2L parameter comparison is
Figure 1 and defines its own points, ranges and ratios. Section 5.1 gives
the cross-arm speedup ranges and the denominator for 3R. Rebuilt the
paper, checked the supplementary pages and references, and ran all 132
tests. The PDF is on PR 41. Review files are local under data/pr41-supplement*.

Results is now Section 4. Model and algorithms follows as Section 5,
before Discussion. Verified all four model subsections against the previous
draft and checked the section transitions and cross-references in the PDF.
All 132 tests passed. The build log and review pages are local under
data/pr41-model-move*. Next action is author review on PR 41.

### Results revision from upstream 2a3956c • 21 December

| Subsection | Proposition and supporting observations |
| --- | --- |
| Efficient matching against large ARGs | Rice paired scores, time and traceback at the fixed NAM setting establish the engine improvement. Viral budget-specific medians distinguish engine performance from pruning. Canadian batch time and RSS establish absolute scale. |
| Competitive statistical inference on ARGs | Compare phased and unphased dosage on the same Canadian masks. Contrast local switches with whole-chromosome Hamming error and the archived gap counts. Use batch resources at 100,000 donors to quantify feasibility. |
| Statistical inference with estimated crop ARGs | Whole-arm predictions, MAF strata and WGS phase provenance qualify the comparison. The paired HDRA contrast isolates the change of observation source. The 41-accession rescore checks the role of close donors. |
| Statistical and computational trade-offs | Use the fixed-model contrasts, rank timings and separate 2L matching sensitivities to explain which settings changed accuracy or cost in the evaluated workloads. |

The preceding manuscript, original plotting implementation and all original
tables are available together at upstream commit 2a3956c.

The assembled Results has five main figures, twelve supplementary figures
and a supplementary whole-arm rice cost table. Both original human
matching curves appear in the main composite. The full viral comparison
remains in the supplement. The measured-array figure retains the original
bars and intervals, with the within-method increases in its caption.

The integration branch is `results-narrative`. The figure branches are in
[draft PR 42](https://github.com/jeromekelleher/tsls-tech-report/pull/42),
[draft PR 43](https://github.com/jeromekelleher/tsls-tech-report/pull/43)
and [draft PR 44](https://github.com/jeromekelleher/tsls-tech-report/pull/44).
The [compiled report](https://github.com/jeromekelleher-bot/tsls-tech-report/blob/3cf1f5eb479bbb1bf29c9cb12333ab135273eecb/paper.pdf)
and all five previews are on the bot fork.

Checked the main plotted estimates against the original scoring and timing
rows and the masking comparison against matched batch offsets on each
arm. The 29-of-50 centromeric count is the earlier saved-phase aggregate.
All costs are existing measurements and all figure builds use committed
CSVs. No individual predictions were rescored. The 33 held rice matching
extensions remain held. No benchmark jobs were active or launched. All
132 tests passed with the historical comparator. Reviewed the PDF pages,
units, captions and references. Audit logs and renderings are VM-only
under data/narrative-*. Next action is author review of the integrated PR.

### Author Results revision • 21 December

The supplied four-subsection Results replaces the preceding draft on
[PR 45](https://github.com/jeromekelleher/tsls-tech-report/pull/45).
Each of the five main figures now appears with text on its own Results
page. The measured-array table and the close-donor rescore are Table S2,
following the whole-arm cost table. The previous manuscript and plot source
are at d9d5c02, with the original plots in its compiled preview.

The scientific review traced matching ratios, dosage and phase estimates,
intervals and costs to the committed CSVs. In the single-pass viral summary
the two stricter budgets reduced median time for tsls. The loosest and
unpruned medians were essentially equal. All pruned scores matched their
unpruned optima. The human and rice costs are batch measurements, and the
centromere count is inherited from the archived saved-phase analysis.
Figure 3C retains all switch intervals, whose lower bounds are positive.
Figure 5 connects the same whole-arm estimates and the supplement retains
the paired difference intervals.

The complete manuscript builds with resolved references. All 132 tests
passed. The PDF and main-figure previews accompany PR 45. Logs and review
pages are local in data/results-author/. No benchmark jobs are active.
The 33 held extensions remain held. Next action is author review.

The manuscript now uses the article class defaults for all 17 figures and
five tables. The two matching figures follow the matching subsection in
the source. The rendered Results heading and opening discussion precede
Figure 1. Checked the PDF and all figure and table references. All 132
tests passed. Local review files are in data/float-defaults/.

All five main figure environments now immediately precede the paragraph
that first cites them in the source. This preserves the author's moves of
Figures 1 and 2 and the separate Supplementary Data section. With default
float placement LaTeX puts Figure 1 above the Results heading on page 3.
Checked the rendered pages and cross-references. All 132 tests passed.
Local build and review files are in data/figure-source-order/.

### PR 45 review

The figure-order checkpoint is 7deb4ff. The review revision cites all
twelve supplementary figures in first-mention order and links the rice
close-donor rescore to Results. The manuscript defines the pruning budget,
names the copying rules and rank, and uses “sequence-derived array”
throughout the rice comparisons. Verified the added timing, phase and
sensitivity statements against the committed measurements.

The prediction plots now check that their fixed scales contain each
estimate and interval. Three regression cases cover a zero lower bound on
the log scale and upper bounds outside the log and linear scales. All 135
tests passed. Checked references and inspected the rebuilt Results, revised
plots and supplementary tables. No benchmark jobs were launched. Logs and
audit files are local in data/pr45-review/. Next action is author review.

Each Results subsection now names its model operations and points readers
to the relevant definitions in Model and algorithms. Section 5.3 gives
the conversion from the viral mismatch budget to the Viterbi threshold.
Verified the formula for all three budgets against the frozen benchmark,
checked the PDF section destinations and inspected the rendered pages.
All 135 tests passed. Review files are local in data/results-model-refs/.
No benchmark jobs were launched. Next action is author review on PR 45.

Section 4.2 now explains that the simulated ARG was deliberately trimmed
at the centromere, while the reference haplotype labels span the gap.
Figure 3D reports the original chromosome-wide Hamming error. The
protocol records a preference for per-arm scoring in future analyses.
Rebuilt the manuscript, inspected the Results and caption, and ran all
135 tests. No predictions were rescored. Review files are local in
data/centromere-interpretation/. Next action is author review on PR 45.

All four Results subsections now link datasets and analyses to their
Evaluation methods subsections at first mention, using “(Methods §7.5)”
for a single reference. Checked all nine Methods destinations in the PDF
and inspected the rendered Results. All 135 tests passed. Review files
are local in data/results-methods-refs/. Next action is author review on PR 45.

Checked every occurrence of “data” in the compiled manuscript and corrected
two instances of plural agreement in Results. The PDF builds cleanly and
all 135 tests pass. Local review files are in data/singular-data/.

Results now identifies the 50 rice accessions with both WGS and measured
array genotypes. It explains which WGS calls were supplied at markers and
which were held out for scoring. Checked the shared accession order and
marker mask in the production loader and the whole-arm paired summaries.
The manuscript and plots now use “WGS-derived”. Rebuilt the PDF, inspected
the revised labels and ran all 135 tests. Review files are local in
data/wgs-derived/. Next action is author review on PR 45.

### Introduction citations • 21 December 2026

The introduction on `intro` cites the copying model, Beagle imputation and
phasing, ARG and tree-sequence representations, tsinfer and sc2ts.
The ARG references come from the tskit paper bibliography. The tskit
reference uses the published Nature Methods DOI. The PDF resolves all eight
introduction citations. The test suite reported 128 passed and seven skipped.
Local review files are in data/intro-citations/. No benchmark jobs are active.
For author review, the final paragraph's phasing comparison is broader than
Figure 3 supports for chromosome-wide phase at 100,000 donors.

The manuscript now uses natbib author–year citations and an alphabetical
bibliography. The Canadian dataset entry includes the creator and year
listed on Zenodo. All 14 cited works resolve in the rebuilt PDF. The suite
reported 128 passed and seven skipped. Review files are local in data/natbib/.

Moved the two allele-frequency tables from Appendix B to Supplementary Data.
The first Results citations now run from Table S1 through S4 in order,
covering human frequency, rice frequency, measured rice arrays and rice
prediction cost. Verified the table contents against the preceding commit
and checked the captions and references in the rebuilt PDF. The suite
reported 128 passed and seven skipped. Review files are local in
data/supplementary-tables/. Next action is author review on PR 46.

Supplementary Data now opens with Table S1. The human paired dosage
contrast appears in Results §4.2, the rice dosage intervals in the Figure 5
caption, and the shared rice phasing-link counts in Methods §7.9. Tables
S1 and S2 explain the rare-class denominators. Checked the values against
the committed results and confirmed first-citation order in the rebuilt
PDF. The suite reported 128 passed and seven skipped. Local review files
are in data/supplement-opening/. Next action is author review on PR 46.
