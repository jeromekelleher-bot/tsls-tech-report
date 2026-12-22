# tsls technical report

This repository contains the manuscript, figures, aggregate measurements and
model proofs for the technical report on [tsls](https://github.com/tskit-dev/tsls).

## Read and build

[paper.tex](paper.tex) is the manuscript. Its Evaluation methods section
describes the data, experimental comparisons and scoring.

Run `make` to build paper.pdf with TeX Live (including latex-extra), uv
and GNU Make 4.3 or later. The build uses the committed figure PDFs and
generates the table rows from the committed CSVs. For text edits alone,
`latexmk -pdf paper.tex` also works. Tables show placeholders until their
rows have been generated.

When a plot or its data changes, regenerate the affected PDF explicitly,
for example with `make -B figures/joint.pdf`, and commit it with the source
change. `make figures` generates missing PDFs, and `make clean` preserves
the committed figures.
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
The Python dependencies and benchmark revision are pinned in uv.lock.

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
[the archived rice preparation instructions][rice] for conversion and inference commands.
For [historical matching][matching] place both supplied sc2ts files in
data/sc2ts/. For imputation and phasing obtain
[Beagle 5.5](https://faculty.washington.edu/browning/beagle/beagle.html)
build 27Feb25.75f as data/beagle/beagle.jar. The adapter verifies its digest.

## One design per cohort

For new Canadian inputs finish [target and million-panel extraction][canada].
The small preparation files validate extraction only. Use all 50
diploids for every application. In rice use the 50 paired accessions
for both WGS-derived observations and measured arrays. Keep both
excluded sets for the donor-frequency calculation.

The [archived runner instructions][runners] cover staging, resuming and
scoring. For comparisons with the released tsinfer matcher, install it
separately from the project environment. From the repository root, run

```sh
uv pip install --no-deps --target data/tsinfer051 tsinfer==0.5.1
export PYTHONPATH="$PWD/data/tsinfer051"
```

Inspect the production schedule with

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
`uv run --locked python src/marker_check.py DATA WORK plot_data/marker_frequency.csv`
compares HDRA and WGS allele frequencies at the array markers. DATA is the
rice data folder and WORK holds intermediate files. It needs bcftools.

### Pilot results in Usage guidance

Usage guidance quotes some results that are not described elsewhere in the
manuscript. These are their sources. The rice pilots are in the
rice-arg-prototype repository at commit 7892536 and used earlier tsls versions.

| Result | Source |
| --- | --- |
| RMSE 0.080 and 0.056 from best paths and posterior dosages | rice-arg-prototype `REPORT.md`. Scores 9,827 hidden sites of the first 10,000 on 2L, measured array input. The best paths use the WGS-only reference and give hard genotypes. The targets took part in ARG inference and only their sample nodes were removed. |
| 1,575 to 1,818 errors among tied paths | rice-arg-prototype `results/paths/TIES.md`. 9,784 masked alleles in each of 100 haplotypes from excluded accessions. All rules gave 5,713 switches and 223 mismatches. The default rule gave 1,818, random ties 1,692 and a medoid rule, absent from the evaluated tsls, 1,575. |
| RMSE 0.073, 0.079 and 0.070 on 2L | rice-arg-prototype `results/pilot-100k/` (`tsls.csv`, `beagle-summary.json`). Phased input, 96,156 hidden sites. The best of 11 tsls settings, Beagle defaults and tuned Beagle, all scored on the same 50 targets used for tuning. |
| Ratio of 190 between all and active nodes | [paths.csv](plot_data/models/paths.csv), column `ratio_median` |
| 1.3% of markers and 31% of discordance | [marker_frequency.csv](plot_data/marker_frequency.csv), from `src/marker_check.py` |
| 2R 40% slower than 2L | `solve_s` in the 100,000-site imputation rows of [timings.csv](plot_data/pinned/timings.csv). Marker counts are in `DIAGNOSTICS.md` at commit e4b057f. |
| Difference of 0.31 between windows and a full run | tsls `examples/imputation/README.md` at c3bcc60, "Windows need wide margins". Two 1000 Genomes individuals on chromosome 20p, 18,000 sites. |

The primary batches used Ubuntu on an AWS m7a.xlarge with an AMD EPYC
9R14, Python 3.12.3, the default extension build with GCC 13.3.0 and
OpenJDK 21.0.13.1. The source versions and Python packages are locked.
We validated all five panel sizes from 10 through 100,000 against the
[PR 49 tables](https://github.com/jeromekelleher-bot/tsls/blob/43acc70040bc8c944a8ab10a82a81015d7444c6f/verification/chr20/summary.csv).
Haplotype and dosage RMSE and site-centred squared correlation agreed
to within 1e-10 for both methods on the two overlapping tasks.

The [pinned checkpoint tables](plot_data/pinned/) include partial batches.
Each engine row in a matching batch describes the same queries, so count
paired queries once. The [archived column guide][columns] gives units,
denominators and timing conventions.

The [cancelled sc2ts experiment](plot_data/sc2ts/) contains 246 paired
comparisons from 28 completed batches. Its [provenance and file guide][archive]
documents the archive. The manuscript's replacement experiment uses
[separate results](plot_data/budgets/).

[rice]: https://github.com/jeromekelleher-bot/tsls-tech-report/blob/074fa59a8138f4fb56e27354007a75dc22ff0ca0/RICE.md
[matching]: https://github.com/jeromekelleher-bot/tsls-tech-report/blob/074fa59a8138f4fb56e27354007a75dc22ff0ca0/VITERBI.md
[canada]: https://github.com/jeromekelleher-bot/tsls-tech-report/blob/074fa59a8138f4fb56e27354007a75dc22ff0ca0/CANADIAN.md
[runners]: https://github.com/jeromekelleher-bot/tsls-tech-report/blob/074fa59a8138f4fb56e27354007a75dc22ff0ca0/EXPANDED.md
[columns]: https://github.com/jeromekelleher-bot/tsls-tech-report/blob/074fa59a8138f4fb56e27354007a75dc22ff0ca0/plot_data/pinned/README.md
[archive]: https://github.com/jeromekelleher-bot/tsls-tech-report/blob/074fa59a8138f4fb56e27354007a75dc22ff0ca0/plot_data/sc2ts/README.md
