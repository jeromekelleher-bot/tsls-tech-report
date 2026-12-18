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
