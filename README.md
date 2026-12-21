# tsls technical report

The [work plan](PLAN.md) tracks progress on this report about
[tsls](https://github.com/tskit-dev/tsls). See the [protocol](PROTOCOL.md)
for experimental choices and [issue log](ISSUES.md) for missing information.

## Read and build

[paper.tex](paper.tex) is the design-report outline for the next writing pass.
[paper-original.tex](paper-original.tex) preserves the preceding manuscript,
including its full experimental descriptions. Both use the same figures,
table rows and bibliography. After `make`, use `latexmk -pdf paper-original.tex`
from the repository root to read the illustrated original.

For text edits, run `latexmk -pdf paper.tex` with TeX Live (including
latex-extra). This works from a fresh checkout. Missing generated figures
and tables appear as labelled boxes.

For the illustrated draft, also install uv and GNU Make 4.3 or later.
Run `make` for paper.pdf, `make figures` for the data figures or
`uv run --locked python src/plot.py joint` for a single figure. The build
uses only committed sources and plot_data/ after the environment is synced.
The rice ancestor matching figure labels the number of completed paired
queries per arm and input. Some comparisons cover only a prefix of the panel.

Run `make test` for the quick suite including the historical engine.

## Check the proofs

lean/ states and proves basic properties of the copying model and the
rank-limited diploid approximation. Install
[elan](https://github.com/leanprover/elan) and run `make lean`. The first
run downloads Mathlib and takes about 3 GB of disk. A successful build
checks every proof, since warnings (including `sorry`) are errors.

| File in lean/ArgLS | Contents |
| --- | --- |
| Chain.lean | Path weights, forward and backward recursions, posteriors |
| Viterbi.lean | Viterbi recursion and traceback |
| Model.lean | The three transition models, emissions, imputation |
| Pruning.lean | Viterbi pruning and the cost budgets used by sc2ts |
| Cost.lean | When the path of greatest weight has least cost, moving breakpoints |
| Density.lean | Leaving out unobserved sites |
| Diploid.lean | Pairs of donors, unphased genotypes, dosage |
| Sampling.lean | Sampling paths, genotypes with known phase |
| Rank.lean | Phase histories, merging and its error |
| Phase.lean | Backward pass over phase histories, genotype probabilities, phase decision |
| Loss.lean | The loss when histories are merged |
| Bound.lean | Bound on the total and mean error of limiting the rank |
| Examples.lean | Small exact calculations |

The proofs concern the model in exact arithmetic. They make no claim
about tsls or any other software.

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

## One design per cohort

Read [PROTOCOL.md](PROTOCOL.md) before scheduling. For new Canadian
inputs finish [target and million-panel extraction](CANADIAN.md).
The small preparation files validate extraction only. Use all 50
diploids for every application. In rice use the 50 paired accessions
for both WGS-derived observations and measured arrays. Keep both
excluded sets for the donor-frequency calculation.

Follow [EXPANDED.md](EXPANDED.md) for staging, resuming and scoring.
Install the [historical release](VITERBI.md) separately, then inspect
the production schedule with the following command.

```sh
uv run --locked --extra legacy python src/schedule.py --dry-run
```

Omit `--dry-run` to run. Use one coordinator per VM. The compact CSVs
are updated independently of the paper build. The original pilot runner,
inputs for smaller evaluations and threaded placement experiments are
outside the active design. Their historical code and results are in PR 3.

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
