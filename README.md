# tsls technical report

The [work plan](PLAN.md) tracks progress on this report about
[tsls](https://github.com/tskit-dev/tsls). See the [protocol](PROTOCOL.md)
for experimental choices and [issue log](ISSUES.md) for missing information.

## Read and build

Install uv, GNU Make, latexmk and TeX Live (including latex-extra).
Run `make` for paper.pdf, `make figures` for the data figures or
`uv run --locked python src/plot.py joint` for a single figure. The build
uses only committed sources and plot_data/ after the environment is synced.
Run `make test` for the quick suite including the historical engine.

## Reproduce the experiments

Use Linux with Python 3.12, a C compiler, GNU time and Java 21.
Run `uv sync --locked --extra legacy`. Run experiments from the repository
root. All inputs and raw outputs live under the ignored data/ directory.
The benchmark versions and evaluation protocol are fixed in PROTOCOL.md.

The starting point for the Canadian panels is the
[archived simulated chromosome](https://zenodo.org/records/7702392).
The following commands are **only for a new workspace without prepared panels**.
Allow ample RAM and scratch disk. The simulation itself is never rerun.

```bash
mkdir -p data/source data/beagle
curl -fL https://zenodo.org/records/7702392/files/simulated_chrom_20.ts.tsz \
    -o data/source/simulated_chrom_20.ts.tsz
echo '39eedfd54371bcda567f16d2d9ee3a08  data/source/simulated_chrom_20.ts.tsz' | md5sum -c
uv run --locked python src/prepare.py --root data/source --output data/canadian
```

With prepared panels, `make check-canadian` validates the site order,
mask, sample counts and first ten genotypes across panels. See
[RICE.md](RICE.md) for separate conversion and inference commands.
For [historical matching](VITERBI.md) place both supplied sc2ts files in
data/sc2ts/. For imputation and phasing obtain
[Beagle 5.5](https://faculty.washington.edu/browning/beagle/beagle.html)
build 27Feb25.75f as data/beagle/beagle.jar. The adapter verifies its digest.

Run a complete panel with `uv run --locked python src/run.py batch 10`.
Select individual applications with repeated `--task` options. For example,

```bash
uv run --locked python src/run.py batch 100 --task phasing
uv run --locked python src/run.py batch 10 --task joint --rank 8 --method tsls
uv run --locked python src/run.py batch chr2-left-t24 --sites 10000
uv run --locked python src/run.py batch chr2-left-t24 --sites 10000 --pairs 50 --real
uv run --locked python src/run.py batch 10 --sites 2048 --pairs 1 \
    --task thread-wgs --task thread-prephase --task thread-joint --task thread-stochastic
```

For [threading](THREADING.md) also repeat thread-stochastic with
`--seed 2027`. Keep test runs separate from publication runs. Inspect
data/work/runs/ for manifests, process logs, predictions and completion
records. A matching batch resumes completed stages. Archive a stale
directory before rerunning it. Run `make summarise` to replace the CSVs
with summaries of local runs, then `make` to render. Check that the local
set is complete before publishing. Comparisons across machines should
use independent timings.

## Expanded series

Follow [the expanded worker and queue instructions](EXPANDED.md) for the
100-haplotype cohorts, [direct 0.5.1 replays](VITERBI.md), tuned rice
comparisons and [frequency-stratified statistics](QUALITY.md).
Run only one benchmark queue on a given machine.

## Original control series

Run `uv run --locked --extra legacy python src/pipeline.py --dry-run` to
inspect the schedule. Omit `--dry-run` to run it. Use `--start N --stop M`
for an inclusive range. Run one coordinator, with no overlapping benchmark
processes. It locks data/work/queue.lock, continues independent jobs on
failure and records each outcome in data/work/queue.jsonl. Redirect console
output to a local log. Reinvoke a failed job by number after resolving the
cause. Historical matcher jobs run afresh when explicitly scheduled.
Review their score agreement before using the speed ratios. Generate the
comparison CSV with `uv run --locked --extra legacy python src/pipeline.py
--summarise-matching`.

For a new series start with a clean data/work/ directory. The schedule
uses the inputs in the protocol, first the small panels and then progressively
more expensive jobs. It does not prepare datasets or push results. Keep
the VM alive until measurements finish and the summaries have been checked
and pushed. The host needs room for a 28 GB uncompressed VCF at the largest
Canadian panel size, in addition to the smaller panels and source files.

## Provenance checks

`sha256sum -c inputs.sha256` checks the exact staged inputs, including
the supplied archives and local inference checkpoints. The original
Canadian archive is listed under data/canadian/. Files regenerated on a
new machine can differ in UUIDs, provenance timestamps or absolute paths.
Validate the panel contents and metadata separately in this case.
`uv run --locked python src/prepare.py --array-qc` checks donor pairing
and target exclusion on each rice arm and rewrites plot_data/array_qc.csv
from the HDRA matrix and WGS calls.

The primary batches used Ubuntu on an AWS m7a.xlarge with an AMD EPYC
9R14, Python 3.12.3, the default extension build with GCC 13.3.0 and
OpenJDK 21.0.13.1. The source versions and Python packages are locked.
We validated all five panel sizes from 10 through 100,000 against the
[PR 49 tables](https://github.com/jeromekelleher-bot/tsls/blob/43acc70040bc8c944a8ab10a82a81015d7444c6f/verification/chr20/summary.csv).
Haplotype and dosage RMSE and site-centred squared correlation agreed
to within 1e-10 for both methods on the two overlapping tasks.
