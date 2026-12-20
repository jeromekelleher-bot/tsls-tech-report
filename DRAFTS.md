# Figure data • 20 December 2026

Run `make drafts` from the repository root with uv and Poppler's pdfunite
installed. This refreshes the three derived CSVs, renders individual PDFs
and writes **figures/drafts.pdf**. Run `uv run --locked python src/draft_data.py`
for just the CSVs. The manuscript includes the provisional rice matching
panel, marked as a draft. For a single figure, run `uv run --locked python src/plot.py`
followed by the plot command in the table.

This snapshot combines the manuscript tables from upstream main d8b4c9b, the completed sc2ts study from PR 23 at 176a104 and the provisional benchmark tables from PR 17 at 965cc94. It includes 344 completed primary stages, 94 copying-model stages and all 20 new sc2ts batches. Counts below describe the snapshot. Later checkpoints may have more rows. Check the latest CSVs for coverage.

Start with **plot_data/pinned/derived/predictions.csv** for accuracy and cost, **plot_data/pinned/derived/canada_viterbi.csv** for scaling and **plot_data/pinned/derived/rice_matching.csv** for paired matching. Use **plot_data/budgets/summary.csv** for sc2ts. The individual PDFs in figures/ follow the same order as the combined draft PDF when read in the order below. All data paths in the table are relative to plot_data/ with derived/ referring to pinned/derived/.

| Page and plot command | Data available | What to plot |
|---|---|---|
| 1 · viterbi | derived/canada_viterbi.csv, six Canadian panels from 10 to 1 million donors | Wall seconds per haplotype, peak MiB, batch solve seconds and parent changes. At 1M the run took 44.09 s per haplotype and peaked at 5,995 MiB. |
| 2 · matching | budgets/summary.csv, two engines × four budgets × eight mutation levels × ten queries | Median matching seconds, traceback MiB, peak RSS MiB and optimal count. All 64 cells attained 10/10 optimal scores. At 20 mutations unpruned median times were 88.46 s for tsinfer and 2.47 s for tsls. |
| 3 · rice-matching-draft | derived/rice_matching.csv, 573 of 1,000 paired primary queries | Use analysis=primary. Filled points are complete. Treat partial speedups as provisional. Plot the nine 2L sensitivities separately. |
| 4 · imputation | imputation/ and derived/predictions.csv | Canada, five panels from 10 to 100k. Plot time per haplotype, memory, dosage RMSE and centred r². |
| 5 · maf | imputation/quality.csv and top-level quality.csv | The manuscript uses Canada 100k phased and 10k joint. The pinned data also contain 100k joint. Label any updated comparison explicitly. |
| 6 · rice | rice/ and derived/predictions.csv | Four matched 100k-site windows in the PDF. All four whole arms are also available. Whole-arm dosage RMSE ranges from 0.0671 to 0.0794 for tsls and 0.0653 to 0.0762 for Beagle. |
| 7 · rice-maf | rice/quality.csv and rice-phasing/quality.csv | Four arms × four donor frequency bins. Use r² for imputation and switch disagreement for phasing. Include counts of carriers and links. |
| 8 · models | models/accuracy.csv and paths.csv, plus pinned/models/posterior.csv | Canadian grid of 100, 1k and 10k donors, two transition models and rates 0.1, 0.3, 1, 3 and 10. Plot accuracy against switch odds. Departure mass and parent changes are available separately. |
| 9 · phasing | phasing/ and derived/predictions.csv | Five Canadian panels through 100k, both methods. Show seconds per diploid, peak memory, switch and Hamming errors. |
| 10 · rice-phasing | rice-phasing/ and derived/predictions.csv | All four 100k-site windows. Whole-arm 2L only. Rice measures agreement with stored phase. |
| 11 · joint | joint/ and derived/predictions.csv | Five Canadian panels through 100k, both methods. Show seconds per diploid, peak memory, RMSE and centred r². |
| 12 · rice-joint | rice-joint/quality.csv, with paired differences in rice-joint/contrasts.csv and pinned/contrasts.csv | Dosage RMSE for synthetic and measured HDRA inputs. Contrasts are measured minus synthetic, paired by target. All four 100k-site windows and whole arms 2L and 3R. In the 100k windows only 3R has shared phase links, just four. Prefer dosage for the main contrast. Leave undefined switch differences blank. |
| 13 · assays | array_qc.csv | Missingness and discordance in the descriptive 10k-site pilot. Keep separate from prediction accuracy. |

## Matching coverage

| Arm | Dense WGS / 100 | Masked WGS / 100 | HDRA / 50 |
|---|---:|---:|---:|
| 2L | 100 | 62 | 50 |
| 2R | 100 | 3 | 0 |
| 3L | 100 | 12 | 22 |
| 3R | 100 | 12 | 12 |

The main rice setting uses the NAM map and mismatch probability 1e-20. Dense WGS speedups are 21.3×, 19.7×, 21.0× and 24.3× in arm order. Both engines agreed on scores for all 400 dense queries. Path agreement is a separate measure. Divide the sum of tsinfer 0.5.1 matching times by the sum of tsls matching times over identical queries. Exclude indexing and count paired agreement once. The historical sc2ts records in pinned/ belong to the cancelled design. Only budgets/ describes the replacement study.

## Reading the tables

- The 80 rows at this checkpoint in plot_data/pinned/derived/predictions.csv contain scored, pooled results for 50 diploids, rank 4, with both methods. Use species, panel, task, interval, input and method together. A 100k rice window means sites. A 100k Canadian panel means donors. The Canadian interval always contains 123,285 sites and the array uses 24,805 markers.
- Seconds per target include Beagle export and exclude scoring. Peak RSS is the maximum across included stages. The timings come from concurrent core-pinned runs. Use wall time for end-to-end comparisons. Index and solve times are components. The stage limits in memory_gib are not measurements of peak usage.
- For strata, sensitivities and intervals use pinned/quality.csv. Start with group=all, pairs=50, stratum=all and rank=4. Select real=True for measured HDRA. Keep unrelated (41-person rescore), Canadian rank 2 and 8, and frequency strata separate. Multiply ser and hamming by 100 for percentages. Use r2 for centred dosage r². The low and high columns contain bootstrap bounds where available. Missing values are undefined or unavailable.
- Use pinned/contrasts.csv for paired measured-minus-synthetic differences and their intervals. Multiply delta_ser by 100 for percentage points. Do not infer uncertainty by subtracting separate interval endpoints.
- The eight rice posterior cells listed in pinned/models/failures.csv were awaiting successful retries at this checkpoint. The four rice accuracy contrasts are available in pinned/models/accuracy.csv. Do not plot missing diagnostics as zero.
- The plotting script comes from PR 23 with an added draft rice matching panel. Other PDFs use their existing manuscript tables. The derived CSVs expose newer paired results. The manuscript uses them only for rice matching. Do not concatenate overlapping manuscript and checkpoint tables.
