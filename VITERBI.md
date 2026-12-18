# Historical sample matching

The optional `legacy` extra builds the historical tsinfer-hmm extension from
[tsls commit 1d70724](https://github.com/tskit-dev/tsls/tree/1d70724/tsinfer-hmm).
This package has its own module name. Both matchers run in the same interpreter
with identical NumPy and tskit builds. The report's other workloads need
only the standard environment.

Run from the repository root with existing data. For example,

```sh
uv run --locked --extra legacy python src/viterbi.py sc2ts \
    --queries 4 --penalty 3 --output data/work/virus-k3.csv
uv run --locked --extra legacy python src/viterbi.py chr2-left-t24 \
    --queries 4 --mismatch 1e-20 --output data/work/rice-default.csv
```

These commands load the original inputs and transform them in memory. Give
each replicate and parameter setting its own filename. Keep per-query
outputs local. Compare paired total matching times, stratified by workload
and parameter. The index construction time repeats on every query row and
should be counted just once per batch. Match timing includes creating a
new matcher, executing the HMM and recovering the path. Memory in the CSV
is the matcher's own reported allocation. Process peak RSS for this command
covers both engines and data preparation and cannot be attributed to one
engine.

## Inputs and matching conventions

- For sc2ts, use the two original files named in PLAN.md under data/sc2ts/.
  Take the first requested alignment columns within the initial 10,000
  whose sample IDs do not occur among ARG samples. This is a fixed workload,
  not a population survey. Remove sites with non-ACGT states in the ARG.
  Encode ambiguous target calls and deletions as missing. Use mismatch
  probability 0.0125 and the sc2ts switch odds for the chosen penalty k,
  following [the original benchmark](https://github.com/tskit-dev/tsls/blob/1d70724/benchmarking/engines.py).
  Convert these odds to the equivalent all-nodes probability for tsls.
- For rice, load the arm's existing ancestor checkpoint. Query the first
  homologue of each of the first requested WGS donors in samples.tsv, in
  inference site order. Recode the VCZ alleles relative to ancestral states.
  Use the original default recombination probability 0.01 and vary mismatch
  probability. These are sample-matching workloads, separate from the
  excluded targets used for accuracy assessment.
- In both cases the historical engine requires the 0 to 1 vestigial edge.
  The tsls index omits it while preserving node IDs. Neither engine uses
  optional pruning. Both return segments from right to left.
- Score each path relative to a hypothetical path without switches or
  mismatches. Add log switch odds per switch and log mismatch-to-match
  probability ratio per mismatch. Report exact parent and breakpoint
  agreement separately from agreement in score (absolute tolerance 1e-8).
  Inspect any score disagreement before attributing it to rounding.

## Archive provenance

The supplied alignment matches the MD5 digest of the
[public VCZ](https://zenodo.org/records/16314739). Download it with

```bash
mkdir -p data/sc2ts
curl -fL https://zenodo.org/records/16314739/files/viridian_mafft_2024-10-14_v1.vcz.zip \
    -o data/sc2ts/viridian_mafft_2024-10-14_v1.vcz.zip
```

The reference used here is the supplied v2.2 archive. Its last provenance
record identifies sc2ts 1.0.3.dev56 and metadata minimisation. See
[ISSUES.md](ISSUES.md) for the public access question. The one-query
smoke runs both selected exact matches. They establish compatibility
only and are excluded from the timing series.
