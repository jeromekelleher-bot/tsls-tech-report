# Expanded technical report

## Outcome and priorities

The report must show what each application costs as the reference grows,
how well it predicts held-out data, and how it works on estimated rice ARGs.
Use branch `run-checkpoints` for results after
[PR 3](https://github.com/jeromekelleher/tsls-tech-report/pull/3).
See [PROTOCOL.md](PROTOCOL.md) for frozen designs,
[ISSUES.md](ISSUES.md) for exceptions and [README.md](README.md) for commands.
The 18 December expansion supersedes the earlier limits on cohort and
interval size. Preserve the measured four-pair grid as a reproducibility
control. Use 50 diploids for primary prediction comparisons.

## Execution plan

1. **Recover results before repeating work.** Score completed batches
   independently. Preserve raw files. Verify the Canadian comparisons against
   PR 49 and the call counts against the masks. Label the earlier viral
   reference and artificial rice map explicitly. Never merge rows from
   different workloads into one scaling curve.
2. **Prepare the larger comparisons.** Use the published chromosome 20
   archive and existing permutation. Keep the first eight diploids in the
   target set and add 42 outside the largest donor prefix. Freeze the same
   target and site order across sizes, check overlap and allele coding, and
   prepare a million-haplotype panel for Viterbi. Keep the original panels.
   Monitor peak RSS against 15 GiB. If necessary, separate indexing and
   matching or process contiguous blocks with explicit boundary limitations.
   Never describe independently matched windows as a chromosome-wide path.
3. **Viterbi.** Run the same 100 query haplotypes from 10 through one million
   donors. Report matching, construction, total time and memory. Compare with
   the released tsinfer 0.5 engine where compatible. Identify any historical
   port separately. Use the existing ancestor checkpoints on all four rice
   arms, dense WGS, masked markers and actual HDRA queries. Compare constant
   and genetic-map settings. For sc2ts use v2.3 and the Viridian alignment.
   Screen for reference membership and sample distinct divergence classes
   including hard cases, report errors, changes of parent, score and path
   agreement. Start with small stratified batches before larger replays.
4. **Prediction.** Complete the Canadian rank 2/4/8 sensitivity checks at
   1,000 and 10,000 donors. Use 100 target haplotypes for the expanded grid
   up to 100,000 donors. For rice use the prototype's measured map and tuned
   Beagle specification, all 50 pseudo-array diploids and separately all 50
   HDRA/WGS pairs. Start with a matched arm window, then 100,000 sites per
   arm, then full arms. Phase dense unphased WGS across whole arms. Stage
   long jobs late, reuse packed references, and retain every feasible arm.
   Record the measured limiting resource for any exception.
5. **Statistical audit.** Report error and concordance together with
   empirical dosage correlation, frequency strata, probability calibration
   and informative sample counts. For phase report switch and contiguous
   error summaries, global orientation error and distance between switches.
   Resample whole targets together across methods, preserving both homologues.
   When pooling arms reuse the same target weights. Separate known phase
   from agreement with the stored rice haplotypes. Report the nine flagged
   close matches sensitivity. Interpret inconclusive intervals as such.
6. **Threading.** Retain the brief demonstrations of WGS placement,
   pre-phasing and joint prediction, secondary choice among tied paths and
   terminal edits. Explicitly identify the window and number of placements.
7. **Paper.** Introduction, Results with model and application subsections,
   Discussion and Methods. Figures 1 and 2 show scaling of Viterbi and
   improvement over the historical HMM. Give phased rice imputation a
   dedicated comparison of time, memory and quality with paired intervals.
   Explain the reference, queries, mask, model, units and uncertainty in
   each caption. Use standard Matplotlib colours and readable text. Leave
   placement to LaTeX. Review the rendered PDF at print size.
8. **Acceptance.** Independently audit scientific claims against the compact
   CSVs, build offline without data/, run the quick tests, verify normal
   and recovery commands and publish a final checkpoint. State any
   still-unverified upstream dataset generation steps.

## Scheduling and handoff

The first queue failed to publish later successes because it treated two
Beagle errors as failures of every checkpoint. Track status per cell and
publish validated partial results. A failed method must not invalidate an
unrelated cohort. Run one timed benchmark at once, keep cheaper eligible
jobs ahead of long sweeps, and permit input checks and writing outside the
timed interval. At each handoff inspect tmux, logs, manifests, remaining
disk and the actual Git branch. Requeue failed work only after diagnosis.
Never leave the queue empty while an independent planned job is runnable.

The original 10 to 100,000 Canadian batches have been recovered. All 20
overlapping accuracy rows agree with the historical PR 49 data. The first
rice runs were short-window feasibility measurements. The original
historical comparisons used four rice and two viral queries and are
retained as pilots. Their lack of diversity limits generalisation.

## 18 December handoff

The 1,000,000-haplotype extraction passed the ten-donor comparison
at 123,285 sites. The 100 target haplotypes are disjoint from that
reference. Extraction took 57 s and peaked at 5.61 GiB after replacing
full-tree decoding with simplification to the ten validation samples.
The four-pair Canadian controls through 100,000 and all successful short
rice controls are in plot_data/benchmarks.csv. The current paper still
labels the port and v2.2 results as pilots. Replace these with the direct
0.5.1 measurements after checking agreement, retaining the pilot data.

The operational queue runs in tmux session expand-report, with output
in data/work/schedule.log and per-stage logs under data/work/expanded.
See [EXPANDED.md](EXPANDED.md) for reproduction. There are 430 distinct
stages including exports and scoring, plus the separate rank controls.
The first stage compares three stratified queries on Viridian v2.3
at penalty three. The local wrapper interleaves the two control panel
sizes after 11 and 26 stage attempts. It uses src/run.py batch with
--method tsls and --task joint or phasing for ranks 2 and 8. It publishes
only the compact result files on `run-checkpoints` at checkpoints. The
wrapper and raw data remain on the VM. Inspect failed stage logs and
the Git remote before resuming. Keep the queue separate from the
first-series pipeline.

Next audit the direct comparison scores, then replace the small-cohort
figures using the expanded series once paired cells are available. For
each size compare only like target counts and workloads. Explicitly
label missing cells and any score disagreements. Update captions, text,
and tables together with the plotted series.

## 19 December manuscript checkpoint

The manuscript now uses the results through 7e09db1. Figure 1 covers
100 queries through one million donors. Figure 2 reports the first
three queries per setting with the released 0.5.1 engine. Keep these
triplets fixed until checking larger paired batches. The 12 GiB failures
are documented in ISSUES.md. The new Canadian accuracy panels cover 50
diploids through 10,000 donors for both imputation tasks and 1,000 for
dense phasing. Separate dashed timing controls reach 100,000 donors.
Rice phased imputation covers four 100,000-site windows, joint pseudo-array
results cover three, and observed HDRA results cover four 10,000-site
windows. These are prefixes, not whole arms.

The next update should check the fourth joint window and dense phasing
runs, revise the coverage and captions as the paired CSVs grow, and
retain the separation between rank controls and the 50-diploid series.
The matching plot intentionally selects the first triplet. Revisit
that selection and the score and path agreement counts together.

## Results after PR 3

The running queue continues from the merged manuscript without restarting
any stages. Its local publisher checks the current branch before committing
and pushes only to the bot fork. Each checkpoint can update
`plot_data/timings.csv`, `plot_data/quality.csv`, `plot_data/replays.csv`
and `plot_data/rank.csv`. The manuscript describes the earlier snapshot
until the next review of completed comparisons.
