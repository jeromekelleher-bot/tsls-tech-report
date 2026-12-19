# Experimental protocol

This is the initial design for review. The common comparisons are fixed
below. The final subsection lists decisions to record after resource pilots
and before production measurements. Keep the report focused on performance
of released or upstream functionality. Historical results guide validation.

## Common datasets

### French Canadian chromosome 20

Start with the [published archive](https://zenodo.org/records/7702392)
(MD5 `39eedfd54371bcda567f16d2d9ee3a08`). The original simulation is
outside the reproduction procedure. Port the subset preparation from the
[PR 49 snapshot](https://github.com/jeromekelleher-bot/tsls/tree/43acc70040bc8c944a8ab10a82a81015d7444c6f/verification/chr20).
Use the existing subsets now.

- Preserve paired chromosomes when shuffling individuals with seed 7702392.
  Exclude eight diploids before forming nested panels of 10, 100, 1,000,
  10,000 and 100,000 **reference haplotypes**. Use the same first four
  reserved diploids for each primary measurement. Keep the other four
  excluded and available for a separate, prespecified sensitivity analysis.
- Check all panels against the same 141,504 sites, segregating in the
  smallest reference and carrying one mutation in the largest panel plus
  reserved targets. Preserve the existing random mask of 28,402 typed and
  113,102 hidden sites. Use all retained calls for dense tasks.
- Extract the map from archive provenance, treating missing end rates as
  zero. Preserve the PR's coordinate conversion to one-based VCF and map
  positions. Check reference and target alleles by nucleotide or explicit
  allele mapping before scoring.
- Match the PR 49 imputation baseline using the conserving model,
  per-homolog mismatch probability 0.0005, rank four for diploid inference
  and switch probability `1 - exp(-4 Ne d / n)` for Ne = 10,000, distance
  d in Morgans and n reference haplotypes. Verify against the frozen API.

This experiment estimates scaling at fixed site count with a true genealogy
and ascertainment favouring common variants. Dense simulated inputs mimic
unphased WGS at the retained sites. They exclude variants discovered only
in larger panels. Do not generalise these timings to all segregating sites.

### Rice chromosomes 2 and 3

Use the four estimated donor-only chromosome-arm ARGs described in the
[prototype study](https://github.com/jeromekelleher/rice-arg-prototype/tree/78925362dc08f1374c99ca483164bc9dc931c8e9/results/rice-arms).
Verify the expected 18,935 diploid donors and exclusion of all 100 targets
before ancestor generation and matching. Reject earlier panels containing
targets even if their tips were subsequently removed.

Keep the 50 pseudo-array targets separate from the 50 real HDRA/WGS pairs.
Align assays afresh per arm by position and alleles. Record exclusions,
missing calls and typed-site discordance. Use the same callable scoring
mask across methods. Report the real-array comparison both with all eligible
pairs and excluding the nine flagged close donor matches after verifying
their IDs. Stored WGS phase provides an agreement measure. Only the simulation
has known phase. Document prior use of these samples for prototype tuning.

## Application comparisons

Run each row over the nested panels and on rice. Fix queries across panel
sizes. Measure application-specific costs as well as common batch metrics.

| Application | Inputs and comparator | Outcomes |
| --- | --- | --- |
| Viterbi | Dense held-out haplotypes. Replay rice sample matching on existing ancestors and add real sc2ts queries using both engines | Score, mismatches, switches, exact path agreement, throughput and memory |
| Phased imputation | Mask phased haplotypes to the array. Give Beagle the same phase and typed sites | Hidden haplotype probability RMSE, summed dosage RMSE, site-centred squared correlation |
| WGS phasing | Remove phase from dense diploid calls without applying the array mask. Compare with Beagle | Switch counts and rates, informative links, observed genotype preservation |
| Joint phasing and imputation | Remove phase and mask to simulated or rice array sites. Repeat with actual HDRA calls. Compare with Beagle | Hidden dosage RMSE, site-centred squared correlation, typed phase switches and calibration |
| Threading | Compare phased WGS placement, pre-phasing followed by placement, and joint inference during array placement | Added edges and mutations, typed concordance, hidden accuracy, path diversity and cost |

### Viterbi and historical comparisons

Recover the old tsinfer HMM adapter from the
[historical benchmark](https://github.com/tskit-dev/tsls/tree/1d70724f05f33fd8ac2b44543a745e0d3a54dc1b/benchmarking).
Pin the compatible engine and isolate it from the main environment.
Use identical site order, reference states, query encodings, recombination
and mismatch settings. Cover default and alternative matching penalties.
Check objective equivalence and numerical precision before interpreting
differences as ties. Report speed ratios as old time divided by tsls time.
Distinguish matching speed from whole-pipeline speed.

Select real aligned sc2ts samples reproducibly from the supplied dataset.
Check identifiers against ARG membership, prefer queries absent from the
reference and disclose any overlap. Record site filters, missingness and
any root transformation needed for compatibility. Avoid selecting queries
based on observed speedup.

### Beagle comparisons and scoring

Use Beagle 5.5 build 27Feb25.75f with Java 21. Verify JAR SHA-256
`7319f4af9638be05c18dcc1bfb8fb41a58a09293507ebf0d54617d0e40df5a70`.
Use the same reference haplotypes, genetic map, targets and observations.
Document joint processing by Beagle and independent queries with a shared
index in tsls. Preserve phase for the phased task and verify AP1 + AP2
against DS allowing for output rounding. Use unphased GT for both diploid
tasks. Report any difference in model fitting or input information.

Pool squared errors over eligible hidden calls before taking the square
root. Centre truth and predictions separately within sites before pooling
for squared correlation. Report undefined correlations explicitly. Count
orientation changes between consecutive jointly scorable heterozygotes
within an individual and arm. A global phase reversal contributes no error.
Report missing or discordant genotypes separately. Keep allele and diploid
denominators distinct.

Follow PR 49 for paired uncertainty on the simulation. Resample whole
individuals together across methods 10,000 times with seed 2026, keeping
site centring fixed. Report 2.5 and 97.5 percentiles for tsls minus Beagle.
For rice keep each accession's arms together. Give absolute counts when
errors are sparse. Four targets and a single simulated genealogy limit
what can be concluded from these intervals.

### Threading and stochastic Viterbi

Use small matched examples. Check that the augmented tree sequence loads,
retains donor genotypes and reproduces the intended new calls. Separate
hard genotypes in the tree from posterior probabilities. Compare seeded
optimal traceback with deterministic matching under identical settings.
Verify optimal scores and quantify distinct parent assignments and
breakpoints. Explain how a secondary criterion could select among tied
solutions in tsinfer or sc2ts. Local random tie-breaking implies neither
uniform sampling of complete optimal paths nor posterior uncertainty.
Label posterior draws separately if supported by the frozen revision.

## Measurement and provenance

Use one inference thread for the main comparisons. Record wall time, process
CPU time, peak RSS, batch size and throughput. Record host, compiler, package
versions, commands, seeds, input hashes and runner commit. Distinguish setup,
indexing, inference and output where measurable. Reproduce PR 49 batch
boundaries including startup, input and output, excluding common preparation
and scoring. Show Beagle both with and without the full reference VCF export
cost. Use the larger stage peak for sequential stages. Quote memory per
batch and time per diploid or haplotype explicitly.

Keep raw logs locally. Committed CSVs must identify dataset, task, method,
panel size, region, configuration, replicate and units, with links to the
run manifest. Preserve sufficient aggregate counts to check denominators.
Identify single timings and report variation for repeats. Never interpolate
unfinished measurements or treat a failed run as a zero.

## Decisions to freeze before production

Use pilots for feasibility and correctness. Record the following here
before starting the corresponding series, without inspecting comparative
test accuracy to choose settings.

- Upstream tsls SHA, comparator versions, model options and random seeds.
- Rice target IDs or deterministic selection rule, regions, rank sensitivity,
  parameter grid, sc2ts query selection and threading draw count.
- Timing repeats, memory and disk limits, projected cost and scheduling order.
- Handling of missing calls, score tolerances and calibration bins.

For each amendment record date, rationale, affected rows and whether results
must be rerun. Keep the four-target PR 49 baseline identifiable throughout.

## Benchmark freeze, 18 December 2026

Use tsls c3bcc601dea2d000507b11c117b9190e15c65b78 and the historical
extension at 1d70724f05f33fd8ac2b44543a745e0d3a54dc1b. Pin both in uv.lock.
Use the four primary target pairs in stored order. For Canadian Viterbi,
phasing and threading use the same conserving transition and mismatch
settings as imputation. Use one single-thread batch per cell initially,
record the full process peak and mark timings as descriptive.

### First measurement series

- Allocate one timed process at a time on the four-vCPU, 15 GiB VM.
  Reserve 8 GiB free disk beyond estimated export space and limit each
  command to ten hours. Record startup, validation of typed genotypes,
  index and output in batch measurements. Report solver time separately.
  The Beagle batch includes launching the Python adapter and JVM. Charge
  the full shared export to each standalone task. Include the same target
  extraction in export as in tsls. Original PR 49 timings excluded common
  extraction, so compare predictions directly and keep the two timing
  series distinct.
- Start at 10 and 100 Canadian reference haplotypes, then 1,000, 10,000
  and 100,000. Run all 141,504 sites for matching, phasing and imputation.
  Place the first diploid across the first 2,048 retained sites for each
  panel and rice arm. Use seeds 2026 and 2027 for independent stochastic
  traceback replicates, with the two per-homolog seeds defined in THREADING.md.
- Use the first 10,000 sites of each rice arm for a matched initial
  comparison. Use the first four pseudo-array pairs and all 50 real pairs,
  in stored order. Compare a uniform map with switch hazard 1e-5 per bp
  and mismatch 0.001 from the prototype grid, using conserving transitions.
  Express map distances in cM by inverting the Canadian formula at 37,870
  haplotypes. This is an effective map for benchmarking, not a physical
  estimate. Keep full-arm extension separate. The 2,048-site pilot took
  6.6 s for four joint solves, excluding setup.
- Use rank four for primary diploid inference. Check ranks two and eight
  on the smallest panel. For scoring use callable typed heterozygotes with
  concordant dosage. Evaluate hidden sites outside the assay panel even
  when a typed assay has a missing call. Group calibration by predicted
  dosage in bins of width 0.2 with the upper endpoint in the final bin.
- Replay two sc2ts queries at penalties 2, 3 and 4 and four rice ancestor
  queries at mismatch probabilities 1e-20, 1e-10 and 1e-5 on chr2 left.
  See VITERBI.md for query order and thresholds. The unpruned sc2ts pilot
  used 6.3 GiB peak and about three minutes per query. Defer the full
  grid until after the smaller runs.

## Expanded series, 18 December 2026

The original four-pair grid is retained as a fixed-query timing series.
Rank sensitivity at 1,000 and 10,000 uses the same four diploids, all
141,504 sites, ranks 2, 4 and 8, both dense and masked observations,
one thread. Reuse rank four. Run the cheaper comparisons first. The
expanded accuracy cohort is 50 diploids. Never pool timings across these
two workloads. Additional Canadian reference and query subsets come
from the published archive. Preserve existing panels and do not resimulate.
Use sc2ts v2.3 for new comparisons. The earlier v2.2 pilots and the
first effective-map rice comparisons remain historical controls.

Use the common biallelic grid of 123,285 sites (24,805 typed) for the
expanded Canadian comparison. Validate the first ten donors by simplifying
with all sites retained before decoding. Compare 100 dense queries at
six panel sizes through one million. Stop prediction methods at 100,000.
Use the ranks, observation models, target masks and map parameters in
[EXPANDED.md](EXPANDED.md) and [RICE.md](RICE.md). Use 10,000-site
rice imputation and HDRA runs to check the pipeline before the 100,000
site and whole-arm series. Precomputed rice references exclude conversion.
Report export time separately. External GNU time measures single-process
wall time, CPU and peak RSS, excluding scoring. Allow long full-region
runs without the first series' ten-hour limit. Enforce a 12 GiB cgroup
limit per stage and reserve 8 GiB of disk. The 100k Canadian VCF needs
about 25 GB. Tenfold increases in cohort size may require hours per task.

Use [VITERBI.md](VITERBI.md) for the release comparisons. Start with
triplets, extend nominal settings across arms, and run parameter sensitivity
on chromosome 2 left. Time synthetic mosaics separately. Retain every
completed batch and any disagreement in score. The metrics and paired
bootstrap are specified in [QUALITY.md](QUALITY.md).
