# Figure data • 21 December 2026

Run `make drafts` from the repository root with uv and Poppler's pdfunite
installed. This refreshes the three derived CSVs, renders individual PDFs
and writes **figures/drafts.pdf**. Run `uv run --locked python src/draft_data.py`
for just the CSVs. The rice matching panel shows the completed query prefixes. For a single figure, run `uv run --locked python src/plot.py`
followed by the plot command in the table.

[PR 34](https://github.com/jeromekelleher/tsls-tech-report/pull/34) contains the final checkpoint of 379 retained primary stages, 102 copying-model stages and all 20 replacement sc2ts batches.

Start with **plot_data/pinned/derived/predictions.csv** for accuracy and cost, **plot_data/pinned/derived/canada_viterbi.csv** for scaling and **plot_data/pinned/derived/rice_matching.csv** for paired matching. Use **plot_data/budgets/summary.csv** for sc2ts. The individual PDFs in figures/ follow the same order as the combined draft PDF when read in the order below. All data paths in the table are relative to plot_data/ with derived/ referring to pinned/derived/.

| Page and plot command | Data available | What to plot |
|---|---|---|
| 1 · viterbi | derived/canada_viterbi.csv, six Canadian panels from 10 to 1 million donors | Wall seconds per haplotype and peak MiB, from 100 donors upwards. At 1M the run took 44.09 s per haplotype and peaked at 5,995 MiB. |
| 2 · matching | budgets/summary.csv, two engines × four budgets × eight mutation levels × ten queries | Median matching seconds and traceback MiB by budget for both engines, with points shaded by added mutations, ranges over the ten queries and fold improvement labelled. All 64 cells attained 10/10 optimal scores. At 20 mutations unpruned median times were 88.46 s for tsinfer and 2.47 s for tsls. |
| 3 · rice-matching-draft | derived/rice_matching.csv, 684 of 1,000 paired primary queries | Use analysis=primary. Plot mean seconds and traceback MiB per query for both engines with fold improvement labelled. Bars span the minimum and maximum over all completed queries. Label each arm with its completed/planned paired query count. The range describes the completed prefix. Plot the nine 2L sensitivities separately. |
| 4 · imputation | imputation/ and derived/predictions.csv | Canada, five panels from 10 to 100k. Plot from 100 upwards: time per haplotype, memory, dosage RMSE and centred r². |
| 5 · maf | imputation/quality.csv and joint/quality.csv | Compare phased and unphased arrays in the same 100k-donor Canadian panel with identical site classes and carriers. |
| 6 · rice | rice/ and derived/predictions.csv | Both methods on all four whole arms. Whole-arm dosage RMSE ranges from 0.0671 to 0.0794 for tsls and 0.0653 to 0.0762 for Beagle. |
| 7 · rice-maf | rice/quality.csv and rice-phasing/quality.csv | Four whole arms × four donor frequency bins. Use r² for imputation and switch disagreement for phasing. Include counts of carriers and links. |
| 8 · models | models/accuracy.csv and paths.csv, plus pinned/models/posterior.csv | Canadian grid of 100, 1k and 10k donors, two transition models and rates 0.1, 0.3, 1, 3 and 10. Plot accuracy against switch odds for 1k and 10k donors. Departure mass and parent changes are available separately. |
| 9 · phasing | phasing/ and derived/predictions.csv | Five Canadian panels through 100k, both methods. From 100 upwards, show seconds per diploid, peak memory, switch and Hamming errors. |
| 10 · rice-phasing | rice-phasing/ and derived/predictions.csv | Both methods on all four whole arms. Rice measures agreement with stored phase. |
| 11 · joint | joint/ and derived/predictions.csv | Five Canadian panels through 100k, both methods. From 100 upwards, show seconds per diploid, peak memory, RMSE and centred r². |
| 12 · phasing-rank | pinned/quality.csv and pinned/timings.csv | Canadian dense phasing, ranks 2, 4 and 8 at 10, 1k and 10k donors. Switch error with diploid-bootstrap intervals, global Hamming error and elapsed seconds per diploid. |
| 13 · rice-joint | rice-joint/quality.csv, with paired differences in rice-joint/contrasts.csv and pinned/contrasts.csv | Dosage RMSE for synthetic and measured HDRA inputs. Contrasts are measured minus synthetic, paired by target. Compare both methods on all four whole arms. Table 1 rescores the same measured-array predictions on 41 accessions. |
| 14 · assays | array_qc.csv | Missingness and discordance in the descriptive 10k-site pilot. Keep separate from prediction accuracy. |

Use `matching-scale` to compare one viral pass under each pruning budget
with the absolute cost of matching simulated human chromosome 20. Viral
points are the previously reported medians of eight mutation-group medians.
The human panels retain both complete scaling curves for 100 query haplotypes.
The four-arm rice matching plot labels each arm with its completed/planned count.

## Matching coverage

| Arm | WGS / 100 | Synthetic array / 100 | Measured array / 50 |
|---|---:|---:|---:|
| 2L | 100 | 82 | 50 |
| 2R | 100 | 12 | 12 |
| 3L | 100 | 32 | 42 |
| 3R | 100 | 22 | 32 |

All seven batches running at the stopping decision finished. The 33 unstarted matching extensions remain held.

The main rice setting uses the NAM map and mismatch probability 1e-20. WGS speedups are 21.3×, 19.7×, 21.0× and 24.3× in arm order. Both engines agreed on scores for all 400 WGS queries. Path agreement is a separate measure. Divide the sum of tsinfer 0.5.1 matching times by the sum of tsls matching times over identical queries. Exclude indexing and count paired agreement once. The historical sc2ts records in pinned/ belong to the cancelled design. Only budgets/ describes the replacement study.

Use `rice-inference` for hidden-dosage agreement after phased imputation
and switch disagreement after dense phasing of the same 50 accessions on
the four whole arms. Both endpoints use the supplied WGS calls or phase.
Vertical intervals resample diploids. Short windows and the 41-accession
sensitivity are separate.

## Reading the tables

- The 94 rows at this checkpoint in plot_data/pinned/derived/predictions.csv contain scored, pooled results for 50 diploids, rank 4, with both methods. Use species, panel, task, interval, input and method together. A 100k rice window means sites. A 100k Canadian panel means donors. The Canadian interval always contains 123,285 sites and the array uses 24,805 markers.
- Seconds per target include Beagle export and exclude scoring. Peak RSS is the maximum across included stages. The timings come from concurrent core-pinned runs. Use wall time for end-to-end comparisons. Index and solve times are components. The stage limits in memory_gib are not measurements of peak usage.
- For strata, sensitivities and intervals use pinned/quality.csv. Start with group=all, pairs=50, stratum=all and rank=4. Select real=True for measured HDRA. Keep unrelated (41-person rescore), Canadian rank 2 and 8, and frequency strata separate. Multiply ser and hamming by 100 for percentages. Use r2 for centred dosage r². The low and high columns contain bootstrap bounds where available. Missing values are undefined or unavailable.
- Use pinned/contrasts.csv for paired measured-minus-synthetic differences and their intervals. Multiply delta_ser by 100 for percentage points. Do not infer uncertainty by subtracting separate interval endpoints.
- The eight rice posterior retries completed. The posterior diagnostics and the paired copying-rule contrasts use the first 100k sites per arm. See pinned/models/posterior.csv and pinned/models/accuracy.csv.
- Use `uv run --locked python src/plot.py rice-parameters` for the separate 2L parameter figure. Both rice matching figures use the derived matching CSV. Do not concatenate overlapping manuscript and checkpoint tables.

Use `human-inference` for hidden-dosage RMSE with and without marker phase
and dense local and global phase error in the same simulated reference.
The two dosage panels share a linear scale and the two phase panels share
a logarithmic percentage scale. Use the original task figures for costs.

## Timing and memory spread

For box plots or interval plots, start with [matching_spread.csv](plot_data/pinned/matching_spread.csv). Select the NAM map at mismatch 1e-20 for the primary rice comparisons. Use the rows for 2L across all settings for the parameter figure. Each engine has a separate row per condition. See the [column guide](plot_data/pinned/README.md#variation-across-matching-queries) for units and definitions. The viral [summary](plot_data/budgets/summary.csv) uses the same quantile convention. Canadian Viterbi and prediction timings have one observation per panel and method. Their run-to-run spread cannot be estimated from these data.

The [Canadian centromere counts](plot_data/phasing/centromere.csv) record
how many targets changed orientation between the last informative
heterozygote before the gap and the first after it. The counts are
transcribed from the [archived analysis of the saved phase calls](https://github.com/jeromekelleher-bot/tsls-tech-report/blob/e4b057f1912a0f391c4a3a267e8a78283184d872/DIAGNOSTICS.md#one-canadian-phase-decision-affects-both-chromosome-arms).
For the within-haplotype rice masking comparison, sum matching seconds in
pinned/matching.csv on the NAM map at mismatch 1e-20. For each arm and
engine retain WGS batches with the same query offsets and counts as the
completed synthetic-array batches. The rice matching figure shows all completed queries
for each input.
