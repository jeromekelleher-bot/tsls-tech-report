# Experimental protocol • 19 December

This design supersedes the pilot and control series. Use one fixed cohort
of 50 diploids per species. Keep the same order within and across tasks.
The primary unit of uncertainty is the diploid. A haploid solve uses
both homologues as two queries from that individual.

The 21 December restructuring uses the existing evaluation to support a
design report. Posterior path sampling enters the algorithm description
only. The existing protocol, measurements and held comparisons stand.

## Inputs and outcomes

| Task | Input per target | Evaluation |
| --- | --- | --- |
| Viterbi | Two dense phased haplotypes | Path score, parent changes, mismatches, cost |
| Phased imputation | True or stored haplotypes at the array mask only | Hidden diploid dosage and genotype probabilities |
| Dense phasing | Sum both WGS alleles at every retained site and discard phase | Phase at consecutive heterozygotes |
| Joint inference | Unphased WGS counts at the same array mask | Hidden dosage and phase at typed heterozygotes |
| Joint inference, measured rice | Actual HDRA genotypes, preserving missing calls | Same WGS truth and hidden positions as the synthetic array |

Compare tsls with Beagle 5.5 for prediction. Hold the observations and
donor haplotypes fixed between methods. Compare phased versus unphased
synthetic arrays to measure the cost of unknown phase. Compare synthetic
versus observed unphased arrays within each method to measure the combined
effect of assay disagreement and missing calls. Do not interpret that
contrast as a pure genotyping error effect. The historical haploid engine
comparison below is separate from prediction.

## French Canadian chromosome 20

Start with the [published simulation](https://zenodo.org/records/7702392).
Never resimulate. See [CANADIAN.md](CANADIAN.md) for extraction and
[PR 49](https://github.com/tskit-dev/tsls/pull/49) for provenance.
Use `test100.npz` in original target-node order. In the seeded haplotype
permutation the target indices are [0,16) followed by [1000016,1000100).
Donors are prefixes of [16,1000016). All ranges preserve diploids.
The small preparation files establish the allele grid and validate
extraction. They never define a second evaluation cohort.

- Fix 123,285 biallelic positions, 24,805 typed and 98,480 hidden.
  Dense observations cover every retained site. Selection favours alleles
  segregating in the smallest reference.
- Use 10, 100, 1,000, 10,000 and 100,000 reference haplotypes for every
  task. Extend Viterbi alone to 1,000,000. Use the chromosome map,
  conserving transitions, mismatch 0.0005 and switch probability
  `1 - exp(-4 Ne d / n)` for Ne 10,000, distance d in Morgans and n donors.
- Primary diploid rank is four. Repeat tsls dense phasing and joint
  inference at ranks two and eight at 10, 1,000 and 10,000 donors.
  Hold the individual, mask, map and site order fixed. Keep these
  sensitivity measurements separate from the primary curves.

## Rice chromosomes 2 and 3

Use exactly `panel.json["paired"]` in stored order on 2L, 2R, 3L and 3R.
Every target has phased WGS and measured HDRA. Both sets of 50 excluded
accessions remain absent from all 18,935-diploid donor panels and ancestor
generation. The other list (`masked`) was used for development. It is
needed for donor allele counts only. **Masked describes observations,
never a different target list.** Never use donor rows as evaluation queries.

Use [RICE.md](RICE.md) for preparation, the published NAM events, the
prototype's frozen Beagle settings and allele alignment. Use tree-node
tsls prediction with mismatch 0.001 and hazard 1e-5 per base. Keep
these workflow-specific configurations fixed. Compare like intervals
within each arm. The first 100,000 retained sites are the common interim
window. Whole arms are the primary goal. The 10,000-site measured HDRA
pilot and QC remain descriptive. Never compare a pilot against a longer
synthetic interval. Do not pool arm windows with whole arms.

For synthetic arrays mask the paired WGS to markers matched by position
and alleles. For observed data use HDRA on those same markers. Exclude
all assayed sites from hidden dosage scoring even if the assay call is
missing. Require jointly heterozygous observed and WGS calls for phase.
Compare phase across designs only on shared informative links. Stored
rice phase measures agreement. Only Canada supplies known phase.

Score all 50 first. As a sensitivity, exclude the same nine accessions
flagged in `paired_neighbours` across rice prediction tasks. Subset
predictions, preserving both homologues. Never refit or time a 41-person
batch. Keep the comparison between observation types paired by target
and use the same bootstrap draws across methods and arms.

## Historical matching

Follow [VITERBI.md](VITERBI.md). Compare tsinfer 0.5.1 and tsls on
the same pre-insertion ancestor checkpoint and the same query order.
Rice WGS and masked WGS each have 100 haplotypes. HDRA supplies one
partial haplotype per accession by masking heterozygotes and missing
calls. Report times per query and speed ratios within each condition.
The NAM map with mismatch 1e-20 is the main rice setting. Retain the
constant 0.01 and 1e-8 sensitivity comparisons on 2L separately.
Partial batches are operational checkpoints. Only report completed
matched query sets as full-cohort results. Check log scores and exact
paths separately before interpreting speedups.

### sc2ts by distance from the ARG

This experiment replaces the sc2ts design cancelled on 19 December. It
measures how matching time and memory depend on a haplotype's distance
from the ARG and on the pruning threshold. Most new genomes are within a
few mutations of one already in the ARG, and sc2ts relies on strict
thresholds to match them cheaply. Use src/budgets.py. The commands are
in [VITERBI.md](VITERBI.md).

- **Reference:** the Viridian v2.3 ARG without the sites that have an
  allele other than A, C, G or T.
- **Queries:** 80 distinct samples, drawn at random (seed 2026) from those
  dated within 90 days of the newest sample in the ARG. Start from each
  sample's own row in the Viridian alignment. Ambiguous calls and
  deletions are missing. Apply no call-rate filter, so that missingness
  is realistic. Redraw a sample if any called site differs from its own
  ARG node, and report how many were redrawn.
- **Mutations:** 0, 1, 2, 3, 4, 5, 10 or 20, with 10 queries at each.
  Choose distinct called sites uniformly and change each to a random
  different base. Use no recombinants.
- **Model:** k = 4 and mismatch probability 0.0125, with equal switch odds
  in both engines.
- **Thresholds:** the sc2ts rule for budgets of 1, 2 and 3 mismatches, and
  none. Each is a single pass. Give both engines the same threshold.
- **Runs:** every query at every threshold with tsinfer 0.5.1 and tsls,
  640 matches in total. Run each engine in its own process.
- **Outcomes:** wall time, traceback memory and peak process memory per
  match, stratified by engine, threshold and number of mutations. Report
  index construction separately.

Count the optimal paths in each stratum by comparing a pruned path's score
with the same engine's unpruned score. A path that costs more than the
budget may not be optimal. Keep its timing and show the count beside it.
The engines treat pruned nodes differently, so their paths can also
differ beyond the budget. Expect equal scores within the budget and
without a threshold, and investigate any difference there. The strata have
equal sizes by design. Do not pool them into an average cost for sc2ts,
because real samples are not spread evenly across them.

The cancelled design matched samples absent from the ARG, and synthetic
mosaics, without a threshold. Its 246 completed comparisons are a partial
archive in [plot_data/sc2ts](plot_data/sc2ts/README.md), with the batch
ledger in plot_data/pinned/sc2ts.csv. Do not retry its interrupted
batches or combine the two sets of results.

## Measurement and reporting

Use the locked tsls revision. Record setup, solver, export and batch wall
time, CPU time and peak RSS. One inference thread per batch. Count shared
export in each standalone Beagle task, and report whether donors were
prepacked. Exclude statistical scoring. Check space for the 25 GB Canadian
donor VCF and keep 8 GiB spare.

On 19 December the user prioritised comparable scaling and utilisation
over isolated timing. Measure the 412 active primary stages on the new VM, giving priority
to unfinished jobs. Retain the 65 earlier checkpoints separately for
validation. Repeating them under the same pinning policy avoids a host
change partway along a curve. Use one physical core per active process
tree, with distinct cores across workers. Allow concurrent timings for
the report. Record host, CPU ID, worker ceiling, memory cap and start
and finish times. Check CPU against wall time and inspect overlap before
interpreting differences. Shared cache, memory bandwidth and I/O can
affect elapsed times even with pinning. Describe scaling under concurrent
load and keep results from other hosts separate. No change to cohorts,
intervals, parameters, inference threads or endpoints.
Keep failures visible and continue independent jobs.

Use [QUALITY.md](QUALITY.md) for metrics, frequency strata, denominators
and 10,000 paired diploid resamples (seed 2026). Report dosage error,
correlation, hard-call concordance, calibration, switches, flips and
global phase error together. Leave undefined rates blank. Never fill
a missing cell with an earlier cohort or claim timings for an unmeasured
workload. See [EXPANDED.md](EXPANDED.md) for execution.

### Reporting checkpoints after PR 4

On 19 December the user requested regular aggregate checkpoints and
figure-level PRs with previews. This changes presentation only. Share
partial results separately from the data used to build the manuscript.
Keep intervals, ranks, exclusions and matching conditions identifiable.
A figure update includes its data, caption and associated quantitative
claims. No additional runs are required by this change.

### Memory adjustment on 19 December

At the user's request, sample host and worker memory for 30 minutes and
increase parallelism within the 46-core ceiling. After the diagnostics
finished, increase the total allowance from 272 to 340 GiB in steps.
Reserve full per-worker hard limits. Keep existing processes pinned
with unchanged limits. For future whole-arm rice solves, size the limits
by arm and solver. For Viridian penalties 3 and 4 use 28 GiB and retry
the two failed batches with unchanged query ranges. No completed result
needs a rerun. Record the cap and overlap as before.

### Copying-model sensitivity (issue 12, 19 December)

Use the original ordered 50 diploids and original observations in each
species. On the Canadian 100, 1,000 and 10,000 panels, compare tree_nodes
and conserving at hazard multipliers 0.1, 0.3, 1, 3 and 10. Multiply
the exponent before converting to probability. Score phased imputation
at hidden sites overall and by donor MAF with the existing paired
bootstrap. Use dense Viterbi queries for parent changes, changes where
the old parent disappears, and mismatches. Reuse nominal conserving
imputation. Describe the entire grid without choosing a rate or comparing
raw likelihoods. Mark nominal all_nodes odds using the same map. If
the active count varies by more than 1% of its median across sites,
also run nominal all_nodes on that Canadian panel. This operational
threshold is fixed before inspecting state counts.

For rice change only tree_nodes to conserving on the four synthetic
100,000-site imputation prefixes. Pair conserving minus tree_nodes for
RMSE and centred r-squared and retain Beagle as the existing reference.
Do not extend the experiment to phasing or joint inference.

Record the distribution of active counts and total-to-active ratios.
Measure posterior mass lost from the active set between consecutive
sites under masked imputation, summed per haplotype then averaged,
and compare with the sum of switch probabilities. Use the same
site order for dense path departures. Keep these diagnostics and
the sweep separate from primary speed measurements.

The Canadian active counts span 198–199, 1,980–1,997 and
18,969–19,094 respectively. All ranges fall below the threshold.
Use mean switch odds per destination site (exclude the initial site)
as the horizontal coordinate, computing the all_nodes reference
directly from the nominal map and total node count. The posterior
diagnostic covers all 30 Canadian conditions and both models at the
nominal rate on the four rice prefixes.

### Parallel model jobs on 19 December

To raise utilisation, replace the single model worker with up to 20
independent workers pinned outside the primary and mosaic pools. Keep
the primary limits and existing workers unchanged. Reserve at most
112 GiB of model worker limits. For each admission require MemAvailable
to exceed the combined model limits including the new job by at least
128 GiB. Recheck between staggered starts. This allows combined hard
limits across pools to exceed installed memory. Monitor actual usage,
pressure and failures. Give larger limits to posterior diagnostics.
Only scheduling changes. Keep the same worker fingerprint, job keys,
cohorts and comparisons. Include CPU, worker ceiling and hard limit
in every timing record. Do not mix model stage timings with scaling.

### Reporting by donor minor allele frequency

On 19 December the user asked for results by donor minor allele frequency.
Plot the existing strata for phased imputation and dense phasing on all
four rice arms, and for imputation in the largest committed Canadian panel
of each task (initially 100,000 donors phased, 10,000 joint). Use centred r² and
switch error, and tabulate carriers and links. Keep the pooled figures.
Replace the pooled table of ten imputation measures, which common variants
dominate, with r², IQS and carrier sensitivity by frequency class. Give
non-reference concordance by class only for rice, because near-fixed
derived alleles dominate it at rare sites in the simulation.
This reads the committed CSVs. No change to cohorts, strata or runs.

### Interleaving the replacement sc2ts runs

On 19 December the user requested staggering memory-intensive matches.
Keep the eight queries per batch and all four budgets. Rotate the first
query by three positions between successive batches, identically in
both engines, retaining the original query IDs and low-cost warm-up.
Use one shared lock for all 20-mutation matches and unpruned 10-mutation
matches. Acquire it before resetting the memory peak and starting the
match timer. Whole-process time includes any wait. Do not select or
discard measurements on the basis of runtime or memory.

### Adaptive primary admission on 19 December

For the remaining Canadian and rice stages, replace the 340 GiB sum
of limits with the estimates in src/admission.py. The main pool had
reserved 340 GiB with over 220 GiB still available on the host. Reserve
growth from each primary worker's current cgroup usage to the larger
of its observed peak and the estimate for its stage. Admit one stage
at least eight seconds apart if its estimate leaves 76 GiB available
after this adjustment. Pause starts during memory pressure. Use at most
25 primary cores, excluding all model and pruning study pins, and pause
primary starts at 35 active workers across pools. Other pools retain
their own admission checks. Total hard limits can exceed physical RAM.
Simultaneous peaks remain a risk. Retain the individual limits, failure
records and timing checks. This changes scheduling only. No reruns.

### Lower initial limits and retries on 19 December

For subsequent primary starts, reduce projected headroom from 76 to
40 GiB while retaining the growth charge, pressure check, staggered
starts and distinct cores. Prefer jobs with smaller first limits.
Use 12 GiB for ordinary 2L replay, 20 for 2R and 16 for 3L and 3R.
For masked or HDRA NAM replay start at 22, 32 and 28 GiB respectively.
Limit score and contrast stages to at most 10 GiB initially. Keep the
original limits for long solves and for all workers already running.
The model and sc2ts pools retain their existing policies.

After a failed reduced-limit attempt, require the exact systemd scope's
OOM result before making one retry at the original limit. Reserve that
limit for the retry. Preserve failed attempt logs, timing files and
journal evidence locally. Leave other errors and exhausted retries
visible. Record the successful attempt's actual limit and elapsed time
in the timing table. This excludes failed attempts from reported timings
and can affect comparisons through contention and cache reuse. It changes
neither scientific inputs nor the set of comparisons.

### Rice posterior retries on 20 December

All eight rice posterior runs reached the 24 GiB worker limit. Verify
the individual scope OOM records and retain the original logs. Retry
each once on reserved model CPU 15 with an 80 GiB cap, one at a time,
requiring at least 160 GiB available and zero ten-second memory pressure
at admission. This replaces the earlier 128 GiB additional reservation
for these retries. Keep the same frozen inputs, workers and measurements.
Report the successful timing separately from the failed attempt.

### Figure 3 stopping point and posterior priority on 20 December

The user chose to finish the seven active Figure 3 batches and suspend
unstarted extensions to prioritise posterior diagnostics. At the decision
616 of 1,000 paired queries had completed. The retained prefixes in arm
order 2L, 2R, 3L, 3R are 100 each for WGS, 82, 12, 32, 22 for masked WGS
and 50, 12, 42, 32 for measured HDRA. Keep the original denominators.
The 684 target includes 68 in flight. Report actual paired counts only.
This leaves 33 suspended stages and 379 active or completed primary
stages. Keep the 2L sensitivity and all whole-arm runs unchanged.

Run up to three posterior retries concurrently on distinct model cores
with the same 80 GiB limits. Stagger launches and reserve headroom for
growth and the live primary queue. Keep each original OOM record and
allow one retry per failed stage. No scientific parameters change.

The posterior pool uses model cores 15, 23 and 31. Stagger launches by
at least 45 seconds. Require zero ten-second memory pressure and reserve
80 GiB for a new worker plus 40 GiB for host and scoring. Allow running
posterior workers to grow to 80 GiB (60 GiB for 2L given its observed
54.2 GiB peak), and other workers to grow to 75% of their observed
cgroup peak. Never credit RAM already in use above these estimates.
Hard limits may sum to more than physical RAM.

### Variation across matching queries on 20 December

Summarise the individual query costs behind the rice matching and
parameter figures. Keep the paired prefixes, controls and held batches
unchanged. Also report spread within each sc2ts engine, mutation count
and budget. A single batch is insufficient to estimate run-to-run
variation. Preserve existing prediction intervals and batch costs.

The Canadian Viterbi and prediction workers retained one timed batch
per configuration. Report the batch size and the available costs. Leave
per-query dispersion unestimated. Do not rerun the expensive benchmarks.
Use within-query-set minima, linearly interpolated quartiles, maxima
and sample standard deviations across observed query costs. Exclude
index construction. These summaries describe query variation under
concurrent load and are distinct from bootstrap intervals for accuracy.

### Matched Canadian frequency comparison on 21 December

Use the completed 100,000-donor phased and rank-four joint rows for both
sides of the Canadian frequency comparison and its supplementary table. The targets, array mask, donor
frequencies and hidden sites are identical. This replaces the interim
10,000-donor joint panel using existing measurements.

For the Results draft use all retained sites on 2L, 2R, 3L and 3R for
both prediction methods, frequency strata, the paired assay contrast and
the 41-accession rescore. Keep the assay QC and copying-rule sensitivity
at 10,000 and 100,000 sites per arm respectively. Report the nine existing
Canadian dense-phasing rank measurements with one timed batch per setting.
This presentation change requires no reruns.

### Results presentation on 21 December

Use the completed paired rice matches in Figure 1, with completed and
planned counts by arm and input. Figure 2 combines the existing median of
mutation-group medians for each viral budget with both human scaling curves.
Keep the mutation groups in the supplement. Figures 3 and 4 compare
prediction accuracy on the simulated genealogy and the four whole rice
arms. Figure 5 retains the paired synthetic and measured input comparison.
Move cost, frequency and sensitivity detail to the supplement. Use only
the committed measurements, original settings and existing contrasts.

The author-provided Results revision retains these comparisons. Plot the paired
rice observation conditions as connected estimates and move the measured-array
table with its 41-accession rescore to Supplementary Data. No runs change.

The human and rice donor-frequency tables also appear in Supplementary Data.
Cite each in its corresponding Results comparison and order the supplementary
tables by first citation.

For future human phasing analyses, prefer reporting accuracy separately
for each chromosome arm. For per-arm Hamming error, choose the better
orientation independently on each arm of each diploid. The present
chromosome 20 comparison retains its original whole-chromosome score.
