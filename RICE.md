# Rice reference panels and queries

Use the existing donor-only tree sequences for benchmarks. The preparation
commands below are for reproducing the panels from scratch on a large host.
The full preparation port has **not** been run here. In particular, it
uses a stop and restart at the final ancestor group in place of the
prototype's concurrent checkpoint retention.

## Input files

Place the phased, indexed BCFs `chr_2.conca.bcf`, `chr_3.conca.bcf` and
their CSI indexes under `data/rice/`. They must contain INFO/AA and the
original 19,035 accessions in source order. The BCFs were supplied locally.
A public download location has yet to be confirmed.

Use the [HDRA sample correspondence](https://github.com/jeromekelleher/rice-arg-prototype/blob/78925362dc08f1374c99ca483164bc9dc931c8e9/provenance/hdra/truth-pairs.tsv)
from the prototype, which maps the GEO labels for the published
[Wang et al. pairs](https://doi.org/10.1038/s41467-018-05538-1)
to WGS identifiers. The array data come from
[McCouch et al.](https://doi.org/10.1038/ncomms10532).

```bash
(
  set -e
  cd data/rice
  curl -fLO https://raw.githubusercontent.com/jeromekelleher/rice-arg-prototype/78925362dc08f1374c99ca483164bc9dc931c8e9/provenance/hdra/truth-pairs.tsv
  curl -fL https://www.ricediversity.org/data/sets_hydra/HDRA-G6-4-SNP-MAP.tar.gz -o markers.tar.gz
  curl -fLO https://ftp.ncbi.nlm.nih.gov/geo/series/GSE71nnn/GSE71553/suppl/GSE71553_Matrix.csv.gz
  sha256sum -c <<'HASHES'
709503d8186afa92fe4362c242c1d5aef4f52cdaba1336fad4c5dfcd509b2e5f  truth-pairs.tsv
859195c823d69a47d6b2febe8e1b92cc73e948b7926cd250fd9290667c047a57  markers.tar.gz
040a84f91b60161b9ac05a23bab0514980317644490fc0495c50a11a49dc9051  GSE71553_Matrix.csv.gz
HASHES
)
```

## Reconstructing the ARGs

The port follows the prototype's [inference procedure](https://github.com/jeromekelleher/rice-arg-prototype/blob/78925362dc08f1374c99ca483164bc9dc931c8e9/INFERENCE.md)
and original BCF conversion settings. Use a fresh input directory and a
separate environment for this historical version of tsinfer, which depends
on tsls 0.1.0a1. The original machine allocated up to 132 GiB per arm.
Run the arms sequentially.

```bash
uv venv --python 3.12 data/rice/env
source data/rice/env/bin/activate
uv pip install 'tsinfer @ git+https://github.com/tskit-dev/tsinfer.git@06584833ee1ab8ae91f7277bd4c6d1e672d293e7' \
    'bio2zarr[vcf]==0.2.1' vcztools==0.2.0 zarr==3.4.2 tskit==1.0.4
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 ZARR_ARRAY__WRITE_EMPTY_CHUNKS=True
uv run --no-project python src/rice.py convert 2
uv run --no-project python src/rice.py convert 3
uv run --no-project python src/rice.py panel
for arm in chr2-left-t24 chr2-right-t40 chr3-left-t34 chr3-right-t30
do
    uv run --no-project python src/rice.py infer "$arm" || break
done
deactivate
```

Both chromosomes use the same held-out panel. From 32 chromosome 2 chunks
the original screen selected 959 common markers. It sampled 50 extra
accessions by identifier prefix with seed 42, excluding close matches
(at most 1% dosage disagreement). Nine of the mandatory 50 pairs had
close matches. Each source configuration excludes all 100 accessions
before ancestor generation. The final validation checks sample identity,
coordinates and donor alleles, and writes the site and sample mappings.

| Arm | Last ancestor group | Expected sites | Diploid donors |
| --- | ---: | ---: | ---: |
| chr2-left-t24 | 7620 | 964,303 | 18,935 |
| chr2-right-t40 | 8440 | 1,641,123 | 18,935 |
| chr3-left-t34 | 7906 | 1,310,855 | 18,935 |
| chr3-right-t30 | 10601 | 1,222,077 | 18,935 |

The counts above come from the original validation reports. The source
configurations, sample lists and site mapping lengths have been checked
against the original panel and reports. The original allele audit has
not been repeated.

## Query conventions

`rice.queries` uses tree-site slices and the first n identifiers in the
chosen panel. It returns phased WGS truth in site-major order with adjacent
homologues, and a site-by-individual matrix of unphased array dosages.
Codes 0 and 1 on haplotypes always index genomic REF and ALT. Supply
`alleles` to the tsls index, including when ALT is ancestral.

The default pseudo-array derives its calls from WGS at exact assay
coordinates and matching REF/ALT. With `paired=True`, the reader streams
the original GEO matrix, extracts only matching probes and decodes AA,
AB and BB as 0, 1 and 2. Unknown calls and conflicting duplicate probes
have dosage −1. The typed mask describes assay availability independent
of call completeness. Exclude every typed site from hidden-site scoring.
Keep query extraction outside timed inference.

## Expanded comparison with Beagle

The original 10,000-site pilot exported a VCF from each tree sequence and
used a uniform effective map. Keep these runs distinct from the following
comparison. The expanded series transfers the
[prototype's chromosome 2 settings](https://github.com/jeromekelleher/rice-arg-prototype/tree/78925362dc08f1374c99ca483164bc9dc931c8e9/results/rice-arms).
The 50 pseudo-array targets contributed to the original parameter selection.
The 50 observed-array pairs were reserved for evaluation.

### Reference and map

Stage the [NAM recombination events](https://doi.org/10.6084/m9.figshare.31881931)
and the [Beagle 5.5 converter](https://faculty.washington.edu/browning/beagle/beagle.html).
The code checks their SHA-256 digests.

```bash
curl -fL https://ndownloader.figshare.com/files/63259903 -o data/rice/recombination_samples.txt
curl -fL https://faculty.washington.edu/browning/beagle/bref3.27Feb25.75f.jar -o data/beagle/bref3.jar
```

The existing donor references are under `data/rice/<arm>/donors.bref3`.
To reconstruct them in a fresh workspace with the staged chromosome VCZ
archives, site indexes and panel.json, run the following once. This conversion
streams 18,935 diploids in source order. The original converter used a
14 GiB JVM heap. Rebuilding the references is outside normal benchmarks.

```bash
for arm in chr2-left-t24 chr2-right-t40 chr3-left-t34 chr3-right-t30
do
    uv run --locked python src/rice.py bref "$arm" || break
done
```

For a pilot on chromosome 2 left we checked all donor IDs, marker positions,
alleles and 37,870 haplotype calls per site across the first 2,048 sites
against the source VCZ. The same interval passed a two-diploid Beagle smoke
test for all three tasks. Full reference reconversion has not been run.

The NAM map allocates 151.9 cM on chromosome 2 and 166.8 cM on chromosome 3
in proportion to event counts in 300 kb bins, with a shorter final bin.
We retain the pilot's 12-decimal rounding and place the initial zero at
base 1. Both PLINK maps reproduce the prototype files byte for byte.
`rice.genetic_map(arm, positions)` returns interpolated cM. The map is an
experimental scaling of crossover locations.

### Running the comparisons

Use the first 100,000 retained sites for the initial comparison and then
the entire arm. Preserve target order, masks and alleles across methods.
For WGS phasing remove phase from all calls of the 50 pseudo-array targets.
For imputation keep their typed phase. For joint inference supply unphased
array counts separately for the pseudo-array and actual-array targets.

- `rice.cached_queries(arm, n=50, stop=sites, paired=real, cache_key=key)`
  stores target arrays in `data/rice/cache/`. Supply a key derived from
  source digests and code. Pass `sites=None` for the whole arm.
  `rice.reference(arm, sites=sites, cache_key=key)` caches prefix extracts,
  retaining original node IDs. Whole-arm solves load the full tree sequence
  once per process. For Beagle, use `rice.site_index(query)` in place of
  the tree sequence to avoid loading the ARG. This path requires the
  genomic allele list.
- `beagle.export_all(panel, folder, tuned=True)` writes target VCFs, the map
  and a tuned.json file with the exact reference interval. Use separate
  folders for each arm, mask and site count. `beagle.execute(folder, task)`
  uses the corresponding bref3 reference, a single inference thread, seed 73,
  fixed Ne 3,000,000, err 0.08, cluster 0.0005 cM and 1,600 imputation
  states. The WGS phasing run disables imputation. Phased imputation requests
  allele probabilities. For joint inference pass `gp=True` to request
  genotype probabilities. `beagle.read(panel, task, folder)` returns them
  as `gp[site, pair, count]` when present. Time reference conversion separately
  from inference on these precomputed panels.
- `rice.donor_frequency(arm, masked, paired)` uses genomic ALT counts
  from the chromosome VCZ and subtracts both 50-individual panels' WGS
  dosages before dividing by 37,870. Both inputs must cover the same sites.
  Keep buffered WGS inputs and reference data outside version control.
