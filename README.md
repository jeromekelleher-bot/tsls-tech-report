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
