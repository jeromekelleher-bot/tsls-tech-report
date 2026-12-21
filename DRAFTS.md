# Figure data • 20 December 2026

Run `make drafts` from the repository root with uv and Poppler's pdfunite
installed. This refreshes the three derived CSVs, renders individual PDFs
and writes **figures/drafts.pdf**. Run `uv run --locked python src/draft_data.py`
for just the CSVs. The manuscript includes the provisional rice matching
panel, marked as a draft. For a single figure, run `uv run --locked python src/plot.py`
followed by the plot command in the table.

[PR 32](https://github.com/jeromekelleher/tsls-tech-report/pull/32) includes 363 of 379 retained primary stages, 94 of 102 copying-model stages and all 20 replacement sc2ts batches. The counts below describe the [36b43dc checkpoint](https://github.com/jeromekelleher-bot/tsls-tech-report/commit/36b43dc). Later checkpoints may have more rows.

Start with **plot_data/pinned/derived/predictions.csv** for accuracy and cost, **plot_data/pinned/derived/canada_viterbi.csv** for scaling and **plot_data/pinned/derived/rice_matching.csv** for paired matching. Use **plot_data/budgets/summary.csv** for sc2ts. The individual PDFs in figures/ follow the same order as the combined draft PDF when read in the order below. All data paths in the table are relative to plot_data/ with derived/ referring to pinned/derived/.

| Page and plot command | Data available | What to plot |
|---|---|---|
| 1 · viterbi | derived/canada_viterbi.csv, six Canadian panels from 10 to 1 million donors | Wall seconds per haplotype and peak MiB, from 100 donors upwards. At 1M the run took 44.09 s per haplotype and peaked at 5,995 MiB. |
| 2 · matching | budgets/summary.csv, two engines × four budgets × eight mutation levels × ten queries | Median matching seconds and traceback MiB by budget for both engines, with points shaded by added mutations, ranges over the ten queries and fold improvement labelled. All 64 cells attained 10/10 optimal scores. At 20 mutations unpruned median times were 88.46 s for tsinfer and 2.47 s for tsls. |
| 3 · rice-matching-draft | derived/rice_matching.csv, 626 of 1,000 paired primary queries | Use analysis=primary. Plot mean seconds and traceback MiB per query for both engines with fold improvement labelled. Bars span the minimum and maximum over all completed queries. Label each arm with the number n of query haplotypes rather than completed/planned. Fewer queries come from slow tsinfer runs and give narrower ranges. Plot the nine 2L sensitivities separately. |
| 4 · imputation | imputation/ and derived/predictions.csv | Canada, five panels from 10 to 100k. Plot from 100 upwards: time per haplotype, memory, dosage RMSE and centred r². |
| 5 · maf | imputation/quality.csv and top-level quality.csv | The manuscript uses Canada 100k phased and 10k joint. The pinned data also contain 100k joint. Label any updated comparison explicitly. |
| 6 · rice | rice/ and derived/predictions.csv | Four matched 100k-site windows in the PDF. All four whole arms are also available. Whole-arm dosage RMSE ranges from 0.0671 to 0.0794 for tsls and 0.0653 to 0.0762 for Beagle. |
| 7 · rice-maf | rice/quality.csv and rice-phasing/quality.csv | Four arms × four donor frequency bins. Use r² for imputation and switch disagreement for phasing. Include counts of carriers and links. |
| 8 · models | models/accuracy.csv and paths.csv, plus pinned/models/posterior.csv | Canadian grid of 100, 1k and 10k donors, two transition models and rates 0.1, 0.3, 1, 3 and 10. Plot accuracy against switch odds for 1k and 10k donors. Departure mass and parent changes are available separately. |
| 9 · phasing | phasing/ and derived/predictions.csv | Five Canadian panels through 100k, both methods. From 100 upwards, show seconds per diploid, peak memory, switch and Hamming errors. |
| 10 · rice-phasing | rice-phasing/ and derived/predictions.csv | All four 100k-site windows. Whole-arm results for 2L, 3L and 3R. Rice measures agreement with stored phase. |
| 11 · joint | joint/ and derived/predictions.csv | Five Canadian panels through 100k, both methods. From 100 upwards, show seconds per diploid, peak memory, RMSE and centred r². |
| 12 · rice-joint | rice-joint/quality.csv, with paired differences in rice-joint/contrasts.csv and pinned/contrasts.csv | Dosage RMSE for synthetic and measured HDRA inputs. Contrasts are measured minus synthetic, paired by target. All four 100k-site windows and paired whole arms 2L, 3L and 3R. Whole-arm 2R has synthetic results only. In the 100k windows only 3R has shared phase links, just four. Prefer dosage for the main contrast. Leave undefined switch differences blank. |
| 13 · assays | array_qc.csv | Missingness and discordance in the descriptive 10k-site pilot. Keep separate from prediction accuracy. |

## Matching coverage

| Arm | WGS / 100 | Synthetic array / 100 | Measured array / 50 |
|---|---:|---:|---:|
| 2L | 100 | 82 | 50 |
| 2R | 100 | 3 | 3 |
| 3L | 100 | 22 | 32 |
| 3R | 100 | 12 | 22 |

The original plan called for 1,000 pairs. Seven batches were still running at the stopping decision. One has since finished. The six remaining batches could add 58 pairs for a total of 684. The remaining 33 batches are on hold. The table counts completed batches only.

The main rice setting uses the NAM map and mismatch probability 1e-20. WGS speedups are 21.3×, 19.7×, 21.0× and 24.3× in arm order. Both engines agreed on scores for all 400 WGS queries. Path agreement is a separate measure. Divide the sum of tsinfer 0.5.1 matching times by the sum of tsls matching times over identical queries. Exclude indexing and count paired agreement once. The historical sc2ts records in pinned/ belong to the cancelled design. Only budgets/ describes the replacement study.

## Reading the tables

- The 90 rows at this checkpoint in plot_data/pinned/derived/predictions.csv contain scored, pooled results for 50 diploids, rank 4, with both methods. Use species, panel, task, interval, input and method together. A 100k rice window means sites. A 100k Canadian panel means donors. The Canadian interval always contains 123,285 sites and the array uses 24,805 markers.
- Seconds per target include Beagle export and exclude scoring. Peak RSS is the maximum across included stages. The timings come from concurrent core-pinned runs. Use wall time for end-to-end comparisons. Index and solve times are components. The stage limits in memory_gib are not measurements of peak usage.
- For strata, sensitivities and intervals use pinned/quality.csv. Start with group=all, pairs=50, stratum=all and rank=4. Select real=True for measured HDRA. Keep unrelated (41-person rescore), Canadian rank 2 and 8, and frequency strata separate. Multiply ser and hamming by 100 for percentages. Use r2 for centred dosage r². The low and high columns contain bootstrap bounds where available. Missing values are undefined or unavailable.
- Use pinned/contrasts.csv for paired measured-minus-synthetic differences and their intervals. Multiply delta_ser by 100 for percentage points. Do not infer uncertainty by subtracting separate interval endpoints.
- The eight rice posterior cells listed in pinned/models/failures.csv were awaiting successful retries at this checkpoint. The four rice accuracy contrasts are available in pinned/models/accuracy.csv. Do not plot missing diagnostics as zero.
- Use `uv run --locked python src/plot.py rice-parameters` for the separate 2L parameter figure. Both rice matching figures use the derived matching CSV. Do not concatenate overlapping manuscript and checkpoint tables.

## Timing and memory spread

For box plots or interval plots, start with [matching_spread.csv](plot_data/pinned/matching_spread.csv). Select the NAM map at mismatch 1e-20 for the primary rice comparisons. Use the rows for 2L across all settings for the parameter figure. Each engine has a separate row per condition. See the [column guide](plot_data/pinned/README.md#variation-across-matching-queries) for units and definitions. The viral [summary](plot_data/budgets/summary.csv) uses the same quantile convention. Canadian Viterbi and prediction timings have one observation per panel and method. Their run-to-run spread cannot be estimated from these data.
