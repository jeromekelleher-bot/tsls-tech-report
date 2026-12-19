# Extended accuracy summaries

`quality.scores(panel, task, pred, frequencies, comparator=None)` returns
aggregate records. Rates are fractions. A missing statistic indicates an
undefined denominator or an unavailable input. Each record covers one
reference panel, arm and task. When donor ALT frequencies are available,
report the pooled estimate and separate minor-allele frequency bins with
lower boundaries 0, 0.001, 0.01 and 0.05. The lower boundary is inclusive.
Frequency is recomputed for the reference under study, so the sites in a
bin can change with panel size. The first bin includes monomorphic donors.
`n_sites` counts all positions in that stratum before masking.

## Imputation

Use only positions absent from the assay. A missing genotype on an assayed
marker remains outside the imputation score. Count evaluated diploid
genotypes in `calls`. Here both phased and joint imputation measure
**diploid dosage** against the observed count of allele 1.

- `rmse` and `mae` give root mean squared and mean absolute dosage error.
- `site_r2` averages squared Pearson correlations across sites with variation
  in both truth and dosage. `evaluated_sites` counts those sites. Even two
  distinct pairs can give a perfect correlation in tiny target sets.
- `r2` centres dosage and truth separately within each site and takes the
  squared correlation of the pooled residuals. Every hidden genotype enters
  this calculation, including those at sites with only one varying quantity.
- Use the most probable genotype for hard calls, breaking ties towards
  the smaller count. Without probabilities use the nearest integer dosage,
  rounding exact halves to even. `concordance` counts exact matches.
  `nonref_concordance` excludes jointly zero calls, and `het_concordance`
  restricts to heterozygous truth. `minor_sensitivity` measures detection
  of at least one minor allele among true carriers, treating allele 1 as
  minor at a tie. The corresponding counts are `nonref`, `het` and
  `carriers`. Allele 0 denotes the ancestral state for the simulation
  and the supplied reference allele for rice.
- Where available, normalise the three genotype probabilities to account
  for rounding. For phased imputation convolve the two Bernoulli allele
  predictions under conditional independence. `brier` averages the sum of
  squared errors across all three genotype classes per call. `ece` is the
  mean absolute gap between confidence in the top genotype and the fraction
  correct, grouped by confidence decile of width 0.1 and weighted by bin
  count. The last bin includes confidence one.
- `iqs` is chance-corrected probabilistic agreement. Sum the probability
  assigned to the true genotype over calls to obtain A. For E, replace each
  one-hot truth vector by the empirical target genotype frequencies at
  the same site. The pooled score is (A − E) / (calls − E).

## Phasing

Score consecutive jointly heterozygous observed calls per target. The
joint task uses typed sites only, excluding missing or discordant genotypes.
Each change in orientation relative to the stored phase counts as one
switch. `ser` divides `switches` by `links`. A global homolog exchange
preserves the score. Rice results measure agreement with the WGS phase.
Assign each link to the donor frequency bin of its later heterozygote.

Pair adjacent switches from left to right within each run. Each pair is
one `flips` event assigned to its second switch. Remaining unpaired events
are `isolated_switches`. Across all sites twice the flip count plus the
unpaired count equals the switch count. `mean_switch_bp` averages distances
between consecutive raw switches in the same target, attributed to the
later switch. `switch_gaps` counts distances.

Orient each target globally to minimise mismatched heterozygotes, then
report `hamming` as the pooled mismatch fraction over `phase_hets`. Retain
the global orientation in frequency bins. `perfect` counts targets with no
switch errors among `phase_samples` targets having at least one eligible
link in the stratum.

## Uncertainty

Accumulate per-target sufficient statistics in blocks of 8,192 sites.
Resample whole diploid targets 10,000 times with seed 2026 using the same
weights for both methods. Keep the site centres fixed. For dosage RMSE,
MAE, pooled squared correlation, concordance and switch error, report the
2.5th and 97.5th percentiles over finite estimates and the number of such
replicates. With a comparator, `delta_` columns describe the first method
minus its comparator, calculated within each resample. These intervals
condition on the chosen panel, assay and region. Rare or zero events can
give degenerate intervals.
