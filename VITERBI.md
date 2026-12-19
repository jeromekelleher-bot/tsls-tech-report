# Historical sample matching

Use `--legacy release` to run the original tsinfer 0.5.1 C matcher.
Install its wheel in a separate directory and import only the low-level
`_tsinfer` extension. This isolates the release's Python dependency on
Zarr 2 from the Zarr 3 input readers used here.

```sh
uv pip install --no-deps --target data/tsinfer051 tsinfer==0.5.1
export PYTHONPATH=data/tsinfer051
uv run --locked --extra legacy pytest -q tests/test_viterbi.py
```

The optional project extra also builds a historical **port** of the
matcher. Use `--legacy port` (default) to reproduce earlier experiments.
The port originated at [tsinfer 53d7363](https://github.com/tskit-dev/tsinfer/commit/53d7363bc311ada143ae7624d6f44a608018a000),
317 commits after 0.5.1 according to git describe. It uses MatcherIndexes
in place of TreeSequenceBuilder. The [initial copy](https://github.com/tskit-dev/tsls/commit/0f201bb527d4bee6b9603f3b21d0dd93a76c00ca)
was later extended to [handle recurrent mutations](https://github.com/tskit-dev/tsls/commit/e02655c538e0e419b3b4e9bb56925a24754d7adc).
The extra pins [1d70724](https://github.com/tskit-dev/tsls/tree/1d70724/tsinfer-hmm).
Keep release and port results separate.

## Paired comparisons

The sc2ts commands and sampling description below document the cancelled
19 December design only. Leave it paused pending redesign. Rice matching
continues independently.

Use one pinned core per process tree. The release builder stores several edge indexes
and can require substantially more memory than the port on large rice arms.

```sh
uv run --locked --extra legacy python src/viterbi.py sc2ts --legacy release \
    --queries 3 --penalty 3 --output data/work/virus-k3.csv
uv run --locked --extra legacy python src/viterbi.py sc2ts --legacy release \
    --queries 3 --penalty 4 --input recombinant --output data/work/mosaics-k4.csv
uv run --locked --extra legacy python src/viterbi.py chr2-left-t24 --legacy release \
    --input wgs --queries 4 --mismatch 1e-20 --output data/work/rice-default.csv
uv run --locked --extra legacy python src/viterbi.py chr2-left-t24 --legacy release \
    --input masked --map nam --queries 4 --mismatch 1e-8 --output data/work/rice-array.csv
uv run --locked --extra legacy python src/viterbi.py chr2-left-t24 --legacy release \
    --input hdra --map nam --queries 4 --mismatch 1e-8 --output data/work/rice-hdra.csv
```

Repeat with chr2-right-t40, chr3-left-t34 and chr3-right-t30. Each job
accepts a zero-based `--offset` and a batch length `--queries`. For example,
for WGS after six queries use `--offset 6 --queries 94` to complete 100 queries
without repeating them. Use distinct files per batch, parameter set and
replicate. Keep individual genotypes local. Partial batches are checkpoints only.

## Query selection and matching

**SARS-CoV-2.** For the v2.3 ARG, select eight evenly spaced complete
10,000-column chunks of the Viridian alignment. In each, take up to 128
columns in stored order with IDs absent from ARG samples. Remove reference
sites containing non-ACGT states. Treat ambiguous target alleles and deletions
as missing. Retain queries with at least 99% called sites, sort by the
number of called differences from the site's ancestral allele and split
into thirds. Shuffle within each third with NumPy seed 2026 and cycle
through the thirds in ascending order. These queries cover a range of
divergences from the ancestral sequence. They can still have exact
matches among present-day donors. The earlier `--version 2.2` comparison
used the first absent IDs in the first chunk without stratification.

Use the same 100 measured queries at penalties 2, 3 and 4. The alignment
supplies no validated recombinant status. For the separate penalty-4
stress test, `--input recombinant` takes up to 256 absent columns per
chunk before applying the same filters and stratification. Make 100
mosaics from the first 100 triplets. For both inputs start with three
queries, extend to 12, then add batches of up to ten through 100.
Use the first half of the retained sites from the lower-divergence
query and the remainder from the higher-divergence query. The two source
column indices appear together in the output. Do not pool these controls
with measured samples or infer biological recombination from them.

Use mismatch probability 0.0125 with switch odds
`1.1 * mu^k / (mu^k + (1 - 3*mu)^k)`, following the
[sc2ts benchmark](https://github.com/tskit-dev/tsls/blob/1d70724/benchmarking/engines.py).
The conventional k is 3. Use k of 2 and 4 for sensitivity to the
relative cost of a parent switch. Convert the unweighted odds to the
equivalent all-nodes probability for tsls. These are exact matching
passes without the threshold heuristic used for early sc2ts screening.

**Rice.** Each reference is the existing matched ancestor checkpoint
before adding WGS samples. Keep the same site grid in every condition.

- `wgs` takes both homologues of each paired accession in stored order.
  Query indices 2i and 2i+1 belong to accession i. Masked WGS uses
  those same indices. Complete 100 queries for each condition. HDRA
  uses one partial haplotype per accession and ends at 50.
- `masked` uses the same phased sequences at markers with an exact HDRA
  position and allele match. Other observations are missing.
- `hdra` reads actual array calls in the held-out paired panel's stored order
  (50 accessions maximum). Use only WGS coordinate and allele labels.
  Retain homozygotes and mask both NoCall and unphased heterozygotes,
  counting the latter separately. This measures matching a partial
  haplotype inferred from homozygous genotypes. It cannot measure phasing
  or imputation accuracy.

Recode alleles relative to each site's ancestral state. The original
tsinfer settings are recombination probability 0.01 per interval
(`--map constant`) and mismatch probability 1e-20. For `--map nam` use the
same rice genetic map as the prediction study, with Haldane probability
`(1 - exp(-2d)) / 2` for d in Morgans between consecutive sites.
Use 1e-20 and 1e-8 to reproduce the mismatch settings in the
[tsls sample matching benchmark](https://github.com/tskit-dev/tsls/blob/1d70724/benchmarking/README.md).

## Equivalence and measurement

The historical engine requires the 0 to 1 vestigial edge. The tsls index
omits it and preserves node IDs. For 0.5.1 convert genomic edges to site
intervals, omit empty intervals and restore paths ordered by child and
left coordinate. Convert returned breakpoints back to genomic coordinates.
If 0.5.1 counts fewer eligible nodes than the number of nodes used by
tsls, adjust the recombination probability to preserve switching odds.

Score paths relative to a hypothetical path without switches or mismatches.
Add the log switch odds at each breakpoint and the log mismatch-to-match
probability ratio per mismatch. Report exact parent and breakpoint
agreement separately from agreement in score (absolute tolerance 1e-8).
Inspect any score disagreement before attributing it to rounding.

Compare summed matching times for identical query sets, stratified by
workload, comparator and parameter. Count index construction just once
per engine and batch. Its time repeats on every query row. Match timing
includes constructing a new matcher, executing the HMM and recovering
the path. The rho field records the mean input parameter before conversion.
Memory in the CSV is the matcher's reported allocation. Process peak RSS
covers both engines and data preparation.
