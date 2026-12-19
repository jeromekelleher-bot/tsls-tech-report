# Expanded prediction workers

`src/expanded.py` runs one stage at a time for the 50-diploid series.
Run each series in an isolated work directory. The caller supplies the
input and code digest as `--key`, records timing and decides which successful
jobs can be reused. Include the same source, code and environment digests
for all tasks sharing cached data. Rice frequency scoring uses both sets
of targets, so both sets of input files must be represented in the key.
Use a distinct directory for each arm, sample count, site prefix, rank and
choice of observed or synthetic array. The export can be shared across
tasks in the same directory.

## Small smoke test

This untimed example exercises all four stages after Canadian input
preparation. Keep pilot outputs separate from production measurements.

```bash
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
folder=$(mktemp -d data/work/smoke.XXXXXXXX)
key=$(basename "$folder")
for stage in export tsls beagle score
do
    uv run --locked python src/expanded.py "$stage" 10 "$folder" \
        --key "$key" --sites 2048 --pairs 2 --task joint
done
```

Omit `--sites` and `--pairs` for the whole region and 50 individuals.
The default rank for diploid tsls is four. `--task` accepts `imputation`
(phased sparse targets), `phasing` (dense unphased genotypes), `joint`
(unphased sparse targets) or `viterbi` (dense haplotypes, tsls stage only).
For observed rice arrays choose `--real --task joint` in a separate folder.

## Inputs and models

For a numeric arm, load the corresponding chromosome 20 panel from
`data/canadian/`. For panels through 100,000 haplotypes select the
123,285 retained sites using `indices` in `test100.npz` and validate all
positions. The million-haplotype Viterbi input already has this site set.
The paired targets, map and typed mask come from the same file. Use the
conserving model and the human parameters specified in the protocol.
Count donor frequencies on the specific reference panel being scored.

For a rice arm, use the [rice inputs and cache](RICE.md). The tsls worker
uses the prototype's tree-node model, mismatch probability 0.001 and
switch probability `1 - exp(-1e-5 * distance_bp)`. Beagle uses the
prototype's unscaled NAM map and fixed settings. This compares two fitted
configurations with different recombination models. The 100,000-site
first pass uses a prefix in tree-site order. Full-arm jobs use a single
reference across all targets without segmenting the inference. The
Beagle worker reads the staged compressed donor panel directly.

## Stage boundaries

1. **export** writes target VCFs and the map. For Canada it also writes
   one reference VCF. At 100,000 haplotypes the reference alone occupies
   about 24.7 GB. The export guard reserves 8 GiB beyond the estimated
   requirement. The million-haplotype workload uses only Viterbi.
2. **tsls** builds one shared index and solves all targets sequentially.
   It writes `<task>-tsls.json` with dimensions, model, index time,
   solve time and, for Viterbi, total breakpoints and mismatches.
   Other tasks also produce `<task>-tsls.npz` containing predictions.
3. **beagle** runs one task from the exported inputs. It produces
   `<task>-beagle.vcf.gz`. Joint inference requests genotype probabilities
   and phased imputation requests haplotype allele probabilities.
4. **score** validates the Beagle output and writes `<task>-scores.json`,
   a list of [aggregate statistics](QUALITY.md). Each record identifies
   the method, arm, number of reference haplotypes, site count, cohort,
   task and frequency stratum. With both predictions available, the tsls
   records also contain paired differences (tsls minus Beagle).
   `--method tsls` or `--method beagle` scores a single engine without
   paired differences. Scoring replaces the task's previous score file.
   Each rice prediction analysis includes an additional `unrelated` group
   excluding the nine flagged close matches. This label identifies a
   sensitivity analysis and implies no guarantee of unrelatedness.

5. **contrast** uses the measured and synthetic joint predictions after
   both scores succeed for one arm and interval. The corresponding
   `contrasts.csv` columns are measured minus synthetic within each
   method. Both phase calculations use the same jointly heterozygous
   measured and WGS calls. The mask and hidden dosages are identical.

Report the cost of data export separately and exclude accuracy scoring from
inference time. Keep predictions and individual-level inputs local.

## Unattended queue

Verify staged files with `sha256sum -c inputs.sha256`. Install the isolated
0.5.1 wheel as in [VITERBI.md](VITERBI.md). On a Linux host with a user
systemd manager and GNU time, run from the project root.

```sh
uv run --locked --extra legacy python src/schedule.py --dry-run
uv run --locked --extra legacy python -u src/schedule.py
```

The scheduler takes an exclusive lock in data/work/expanded. It identifies
a series by worker, input manifest, Python, wheel and lockfile digests.
Recheck inputs before resuming. Each successful stage receives a .done
record only after the subprocess exits successfully. Failed stages leave
a .failed marker and log, and independent work continues. Resume with
the same command. Use --retry after diagnosing failed stages, --limit N
to stop after N new attempts and --collect-only to refresh the
compact CSVs from completed stages. The timings table includes scoring
as a separate operation. Replays pair the two matchers by condition and
query number. The quality table includes only completed comparisons.

Only rank-four results feed primary prediction curves. Canadian rank
two and eight use isolated directories and tsls-only scores. Never
select a cohort from the folder suffix. In rice both `-masked` and
`-hdra` contain the same 50 paired accessions. A `source_series` field
on a timing row identifies an independently verified earlier worker
series. Carry forward only completed Canadian 50-diploid stages, actual
HDRA stages and unchanged sc2ts replays from the previous series.
Never copy WGS or masked rice results from the donor or development
lists. Keep old data directories intact for provenance.

### Parallel production

Use a single coordinator. On the 48-CPU, 369 GiB VM the post-diagnostic restart command is

```sh
mkdir -p data/work/scratch
TMPDIR="$PWD/data/work/scratch" uv run --locked --extra legacy python -u src/schedule.py --workers 46 --memory-gib 340
```

The scheduler reserves the full systemd limit for every live stage.
The limits in `memory_gib` range from 3 GiB for small Canadian jobs
to 48 GiB for sparse rice NAM replays. The original 272 GiB budget left room for
two 40 GiB diagnostics. With those finished, 340 GiB leaves about
29 GiB for the OS and other processes. Recheck available memory on restart.
The cap is the sum of the limits of all running jobs, including any
inherited workers. Never run two admission loops on the same queue. Use taskset to pin each worker and its children
to a distinct core, spreading assignments across L3 caches.
The original serial mode retains its 12 GiB cap. The coordinator
rechecks dependencies on completion and collects all successful markers.
A sibling `.hold` file suspends a pending stage until removed. Failed or
held stages block descendants. Extend a replay only after the previous
batch succeeds. Require the corresponding prefix score before launching
a whole-arm solve. A stage limit counts new launches.

Parallel workers use data/work/expanded/pinned/<host>/<key>/, including
scratch/ for temporary files and aggregates/ for atomic CSVs. Use the same
worker options with `--collect-only` after the coordinator stops. Preserve
the original serial series. The worker count is a ceiling. Use the start
and finish timestamps to check overlap. Review results before updating
manuscript CSVs.

## Copying models (issue 12)

Use a completed primary run for the seven nominal imputation baselines.
The baseline directory must contain the three Canadian panels and the four
100,000-site rice cells, each with its imputation-tsls JSON, NPZ and done
record. Verify the input manifest, ordered cohorts, masks and map against
the primary series before starting. The scheduler fingerprints these
baseline files alongside the worker sources and locked inputs. Keep the
baseline path stable on resume. The revised sources would give a new
fingerprint to an ordinary run too, so leave existing primary queues on
their original checkout.

With BASELINE set to the absolute path and CPU set to a physical core
reserved outside the other worker pools, run the following in a separate
checkout with the same data inputs.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
uv run --locked python src/schedule.py --models-from "$BASELINE" --model-cpu "$CPU"
```

Append --dry-run to inspect the grid or --collect-only to refresh its
tables. Each worker has a 12 GiB hard limit. Inspect failed markers and
logs before using --retry. Timings cover whole study stages including
scoring, so exclude them from the primary scaling curves.

The scheduler writes under data/work/expanded/models/HOST/KEY. In
aggregates/, accuracy.csv contains all-site and donor-frequency estimates
for hidden sites. For rice the delta columns are conserving minus
tree_nodes. The unrelated subset is a rescore. Paths in paths.csv use
dense observations and count changes of parent ID, including the subset
where the outgoing parent is absent at the next retained site. The
original timing series counts segment boundaries. In posterior.csv
departure_mass is the mean over 100 masked haplotypes of the sum of
posterior probabilities on departing nodes. Compare it with sum_r.
In both diagnostic tables, tree_odds and all_odds average the per-node
switch-to-stay odds over destination sites. Only use the complete grid
for the figure. Keep raw prediction files local.

### Parallel model queue

For an existing model series, the alternative launcher below accepts
one --cpu argument per reserved physical core. Use the same checkout,
baseline path and environment. Set SERIES to the fingerprinted model
directory. First let any single-core coordinator drain. Both launchers
use the same exclusive lock. The launcher skips successful, held and
failed jobs. Inspect failures before attempting recovery.

```bash
uv run --locked python src/model_pool.py --baseline "$BASELINE" \
    --series "$SERIES" --cpu "$CPU_A" --cpu "$CPU_B" \
    --budget 112 --headroom 128
```

The example gives the model pool up to 112 GiB of combined limits
subject to host memory availability. For each launch it subtracts
the entire pool reservation, including the candidate, from available
host RAM and requires at least 128 GiB left. Model runs have limits of
4–8 GiB for prediction and paths and 4–24 GiB for posterior diagnostics.
See PROTOCOL.md for the concurrent primary workload.
