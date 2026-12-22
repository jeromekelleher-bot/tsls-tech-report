# Working on the tsls technical report

Use this file for standing project instructions and the manuscript's
Evaluation methods for the study design. Update this file when decisions change.

## Scope

Write a concise academic account of what upstream tsls does, when it works
and what it costs. Use the rice prototype to identify final methods and
limitations. Leave its development history and new algorithm research out
of the report. Explain each application before presenting measurements.

The Lean code in lean/ is part of the report. It establishes basic
properties of the model and of the approximations we use. Keep it to the
model. Never state or imply that it verifies tsls. When a statement in the
report's formal properties section changes, change the theorem too.

## Fixed study designs

Keep the design simple. Change one factor per contrast. Do not add a new
cohort, parameter sweep, algorithm, mask, interval or endpoint to fill a missing result. Record any user
change here before scheduling affected work.

- **Exactly 50 diploids per species.** Check ordered identities, both
  homologues and donor exclusion before production. A count alone is
  insufficient. Small fixtures and pilot batches are for validation only.
- **Canada:** use test100.npz, its 123,285 sites and its fixed 24,805-marker
  mask everywhere, including rank sensitivity. Vary only the donor prefix.
  Never restore the smaller evaluations, even as dashed timing curves.
- **Rice:** use the same ordered panel.json paired list for every arm,
  WGS, synthetic arrays, measured HDRA and ancestor matching. Derive
  synthetic calls from those individuals' WGS. Selecting a mask must
  never select individuals. The masked list is excluded from evaluation.
  The 41-accession sensitivity is a rescore of the same predictions.
- **sc2ts:** Use the replacement design in Evaluation methods, run with
  src/budgets.py: recent ARG samples with a known number of added
  mutations, matched at k = 4 under four pruning thresholds. Stagger
  the heavy matches using the runner's common peak lock. The first
  design was cancelled on 19 December. Keep its partial results archived.
  Never schedule or retry it, or pool the two.
- **Issue 12 (19 December)** adds a separate copying-model sensitivity
  analysis. Use the fixed rates in src/schedule.py and the diagnostics
  in src/copying.py.
  Keep all primary settings and results unchanged. Do not select a rate
  on the evaluation targets.
- **Scope:** Viterbi, phased imputation, dense phasing and joint inference.
  Viterbi includes the sc2ts experiment. Threading, placement and
  stochastic traceback experiments are deferred. For the design report,
  describe posterior path sampling as a forward–backward operation.
  Keep threading and placement out of the manuscript.
- **Before publishing:** check task, cohort identity, donor count, sites,
  map, mask, rank and method against Evaluation methods. Compare paired runs
  only at identical intervals. Separate sensitivity results. Keep failed
  cells visible. Never borrow incompatible results to complete a figure.
  Update text, captions, plots and CSVs together at manuscript checkpoints.

## Starting and resuming work

1. Check the branch, PR, working tree and running jobs.
   Reconcile the task list with actual files and completed outputs. Keep
   unrelated changes intact. After PR 4, use separate figure branches from upstream main.
2. Select the cheapest useful unfinished work across the whole paper. Give
   precedence to dependencies that unlock multiple sections. Advance other
   sections when an input or upstream feature is unavailable.
3. Before a production run, document the design in Methods, validate a
   small case, commit the runner and estimate resources. Keep expensive
   panels, large batches and parameter sweeps for the final pass.
4. Save progress at each coherent milestone. Keep machine-specific logs in data/.
   Commit and push regularly to the bot fork. Never merge a PR.
   Checkpoint shared aggregates in a draft PR. As each figure becomes
   ready, open a focused PR with the corresponding text, data and plot.
   Embed a copy of the figure in the PR and preserve concurrent edits.

One coordinator owns the protocol, benchmark queue and manuscript integration.
When dividing work, give each worker bounded files, a specific deliverable
and acceptance checks. Have a separate review pass trace results to inputs
and check scientific claims. Do not let workers independently alter the
benchmark design or launch competing timed jobs.

## Data and execution boundaries

- Copy the required existing inputs into data/. Resolve symlinks, verify
  checksums and keep source files intact. Never commit large inputs, raw
  predictions, individual-level genotypes or local environments.
- Port preparation code, including rice inference and Canadian subset
  generation. Keep the original rice inference and prepared subsets intact in this
  phase. Extract the additional 1M Canadian panel and 100 query haplotypes from the archive. Test on tiny fixtures. Reproduction starts with downloading the
  published Canadian simulation. Never attempt to simulate it again.
- Use the latest upstream tsls from Git at the benchmark freeze. Record
  the resolved revision and use it throughout. Isolate historical comparators.
  No runtime imports from sibling repositories, temporary paths or private
  development builds. Flag upstream gaps explicitly.
- Before launching jobs check available RAM, disk and CPU. For the
  19 December parallel restart, measure scaling with concurrent single-core
  workers pinned to distinct cores on one host. After the memory review,
  use adaptive primary admission with 40 GiB projected headroom. Retry a reduced cap once at the original
  limit after a confirmed OOM. The separate
  model pool uses the adaptive admission policy in src/model_pool.py.
  Keep previous serial
  measurements separate. Record contention and check CPU against wall time.
  Use one coordinator, bounded
  memory and worker counts, and project-local scratch under data/ instead
  of /tmp. Write results atomically and resume only
  when input hashes, settings, code and environment agree. Keep failures
  visible. Never silently shrink a workload, change a mask or replace data.
- Record protocol changes, rationale, affected rows and required reruns.
  Escalate changes to scientific scope or unavailable required inputs.
  Continue independent work. Never select settings on the evaluation data
  or discard an unfavourable comparison.

## Implementation and review

Keep the existing flat module structure and follow tskit Python conventions.
Prefer a few cohesive modules, module-level imports, explicit None checks,
named intermediate steps and dataclasses for structured results. Use uv
for Python commands. Keep plotting in src/plot.py with Click entry points.
Read committed CSVs for every data figure. When data or plotting code
changes, refresh and commit the affected figure PDFs. Keep data preparation and
experiments out of the default paper build.

Organise quick tests in pytest classes with fixtures. Run focused tests
while working and the full suite before handoff once it exists. No plot
snapshot tests. Inspect the built PDF for legibility, citations, units,
cross-references and clipping. Trace quantitative statements to a result
table or cited source. Distinguish measured, reproduced, inherited and
unverified results in the handoff. Report what was pushed and what remains
only on the disposable VM.

## 20 December queue decision

Finish only the Figure 3 batches running at 16:27 UTC. Hold the 33
unstarted extensions. Preserve the planned denominators and mark partial
comparisons. Continue all sensitivity and inference jobs. Prioritise the
confirmed rice posterior retries on separate cores as RAM permits.

For the requested variation summaries use individual matching costs.
Use existing outputs only. Do not rerun expensive benchmarks for spread.

## 21 December manuscript decision

Treat “data” as a singular mass noun throughout the manuscript.
Use natbib author–year citations throughout the manuscript.
Use “WGS-derived” for rice observations taken from whole-genome sequence
at the array marker positions.

Use the technical design, inference workflows and their empirical evaluation
as the structure of paper.tex. The outline pass uses author notes. Preserve the
original manuscript, evidence, captions, references and formal results.

Order the sections as Introduction, Results, Package design and interface,
Usage guidance, Model and algorithms, Evaluation methods, then Conclusions.
There is no Discussion section. Keep the section list at the end of the Introduction in
step with this order. The approved prose
pass covers Model and algorithms and Appendix A. Cite the numbered
model statements from the algorithm that uses them. Keep their hypotheses,
proof sketches and Lean declaration references together in Appendix A.

The approved prose pass also covers Evaluation methods. Describe the experiments in
the first-person plural and cite their figures in Methods. When Results
introduces a dataset or analysis, link to the Methods subsection that
describes the data or the experimental comparison. Use the form
“(Methods §6.5)” with the section number generated by a LaTeX reference.

The approved Results draft covers all five Results comparisons. Use the
100,000-donor Canadian panel on both sides of the Canadian frequency comparison and whole-arm rice
predictions for the primary figures and the measured-array table. Keep the 10,000-site assay
survey and the 100,000-site copying-rule sensitivity at their measured
intervals. Report the nine Canadian dense-phasing rank settings separately.

In the LaTeX source, place each figure environment immediately before the
paragraph that first cites it. Keep supplementary figures and tables in
Supplementary Data. Number supplementary tables in order of first citation.
Begin Supplementary Data with the tables. Put interpretation and scoring
details in Results, Methods or the relevant caption.
Let the document class place all figures and tables. Use plain
`\begin{figure}` and `\begin{table}` throughout, without placement options
or float barriers.

The revised Results has four subsections and five main figures. Lead with
rice ancestor matching, then single-pass viral pruning and human scaling.
Evaluate prediction separately on the known human genealogy and estimated
rice genealogies. Close with copying-rule, rank and matching-cost
sensitivities. Preserve the detailed figures and tables in the supplement
and the preceding manuscript and plot sources in Git.

Use the author-supplied Usage guidance narrative, within two pages. Keep the
sources of its pilot results in the README table.

Use the author-supplied Results narrative. Keep the detailed measured-array
comparison and its close-donor rescore in Supplementary Data.
In each Results subsection, name the operations used and cite the
subsections of Model and algorithms that define them. Cite numbered
mathematical statements from the model discussion rather than Results.

For future human phasing analyses, prefer per-arm summaries. Interpret the
current chromosome-wide result in light of the deliberately trimmed
centromeric interval in the simulated ARG.
