# Experimental protocol • 19 December

This design supersedes the pilot and control series. Use one fixed cohort
of 50 diploids per species. Keep the same order within and across tasks.
The primary unit of uncertainty is the diploid. A haploid solve uses
both homologues as two queries from that individual.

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
The user cancelled the remaining sc2ts runs at 16:09 UTC on 19 December
pending redesign. Preserve the 246 completed comparisons as a partial
archive. Do not retry interrupted batches or prepare the old figure.
See plot_data/pinned/sc2ts.csv for the batch ledger.

The cancelled Viridian v2.3 plan used the same ordered 100 measured haplotypes
at penalties 2, 3 and 4. On 19 December the user requested 100 synthetic
mosaics at penalty 4. Retire the three penalty-3 controls and rerun the
entire stress test. Keep its timings and agreement counts separate.
The measured candidate pool (up to 128 absent IDs per chunk) has 250
eligible genomes. To obtain 100 triplets, take up to 256 absent IDs per
chunk for controls only (355 eligible). Keep the eight chunks, 99% call
threshold, seed, divergence thirds and midpoint rule fixed. Use 200
distinct sources within the controls. Sources may overlap the measured
sample. No measured query or other task changes.
Partial batches are operational checkpoints. Only report completed
matched query sets as full-cohort results. Check log scores and exact
paths separately before interpreting speedups.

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
of each task (100,000 donors phased, 10,000 joint). Use centred r² and
switch error, and tabulate carriers and links. Keep the pooled figures.
Replace the pooled table of ten imputation measures, which common variants
dominate, with r², IQS and carrier sensitivity by frequency class. Give
non-reference concordance by class only for rice, because near-fixed
derived alleles dominate it at rare sites in the simulation.
This reads the committed CSVs. No change to cohorts, strata or runs.
