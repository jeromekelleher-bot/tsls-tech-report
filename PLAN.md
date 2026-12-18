# Report plan and handoff

## Current handoff

**M3 and M4 in progress, PR #2.** Branch `report`. The paper builds from
committed CSVs. Canadian panels passed validation. Primary runs for 10
and 100 haplotypes, rank checks and small threading runs are complete.
Rice staging and first-arm runs are ongoing. See data/work/stage.log,
data/work/rice-first.log and [ISSUES.md](ISSUES.md). No dataset generation
has been run. Next verify the rice pilots, then extend measured coverage.

## Paper outline

Working title *tsls: Li and Stephens inference on tree sequences*.
Use [marin-dna-paper](https://github.com/Open-Athena/marin-dna-paper)
as the layout and figure-build reference. Use the
[rice prototype](https://github.com/jeromekelleher/rice-arg-prototype/tree/78925362dc08f1374c99ca483164bc9dc931c8e9)
as the primary source of applications and
[tsls PR 49](https://github.com/tskit-dev/tsls/pull/49) for scaling.
Verify each method against the frozen upstream implementation.

| Section | Main question | Planned evidence |
| --- | --- | --- |
| 1. Introduction | What problems does tsls solve? | Goals, scope and guide to the report |
| 2. Model and shared methods | How does the genealogy enter the HMM? | Copying states, transitions, emissions, missingness, likelihood models, tree compression, recombination conventions, schematic and study design |
| 3. Viterbi matching | What does an optimal copying path cost to find? | Scaling curves and paired comparisons with the historical tsinfer HMM on rice ancestors and sc2ts |
| 4. Imputation | How accurately can missing alleles be predicted given phase? | Forward-backward probabilities, scaling and paired Beagle comparisons on simulation and rice |
| 5. Phasing | Can phase be recovered from dense genotypes? | Diploid model, approximation rank, WGS switch errors and Beagle comparisons |
| 6. Joint phasing and imputation | How well do sparse unphased arrays recover sequence genotypes? | Simulated masks, rice pseudo-arrays, observed HDRA and Beagle |
| 7. Threading | How can new samples be placed in an ARG? | WGS and array workflows, pre-phasing, joint inference, stochastic Viterbi and placement ambiguity |
| 8. Discussion | Where is each approach practical? | Accuracy, cost, limitations of estimated ARGs and open questions |

Each application gets a panel-size curve and a rice example. Combine panels
where this aids comparison. Keep the main text concise and move detailed
reproduction instructions and extra sensitivity analyses to supporting material.

## Execution order

Work across sections in increasing order of measured cost. Milestones
describe deliverables and may overlap. Complete inexpensive parts of all
sections before devoting the machine to the slowest comparisons.

- [x] **M0 · Planning.** Document scope, agent instructions, protocol and inputs.
- [x] **M1 · Preserve inputs.** Check hashes, dimensions, maps, site order,
  ancestor checkpoints, target identities and exclusions. Record sources,
  commands and versions. Port preparation procedures with fixture tests.
  Mark full regeneration as unverified.
- [x] **M2 · Build and write.** Establish the locked environment, LaTeX build,
  bibliography, Click plotting interface and CSV schema. Draft the introduction,
  model, applications and methods. Check equations against tsls documentation
  and code. Install missing TeX tools. Verify rendering without local datasets.
- [x] **M3 · Validate cheap cases.** Implement shared metrics, tiny tests,
  historical matching and Beagle adapters. Smoke-test all workflows with
  existing small inputs. Compare overlapping results with PR 49. Estimate
  CPU time, memory and temporary storage per job from pilots.
- [ ] **M4 · Broad first pass.** Run the cheapest validated comparisons first,
  including small Canadian panels and representative rice queries. Include
  real sc2ts matching as soon as feasible. Produce provisional CSVs, figures
  and text for each application. Record missing cells explicitly.
- [ ] **M5 · Expensive pass.** Reassess resources after each batch. Fill the
  remaining panel sizes, four-arm rice comparisons, real-array evaluation,
  rank and parameter checks and repeats in estimated cost order. Reuse shared
  exports and release reproducible scratch files only after validation.
  Document any infeasible cells and their measured resource limits.
- [ ] **M6 · Audit.** Review every protocol row, rerun representative small
  cases, reconcile CSVs with logs, check paired comparisons and inspect the
  PDF. Run the full quick suite and build from a clean checkout without data/.
  Update reproduction instructions and push the final review checkpoint.

## Input inventory on this VM

These paths are staging hints only. Report commands must work from local
data or documented public sources. At planning time the VM had four vCPUs,
15 GiB RAM and about 180 GiB free disk. Recheck before copying.

| Input | Existing location or source |
| --- | --- |
| Canadian source | `~/simulated_chrom_20.ts.tsz` from [Zenodo 7702392](https://zenodo.org/records/7702392) |
| Canadian subsets | `/tmp/fc/{10,100,1000,10000,100000}.trees`, `order.npy`, `test.npz`, `chr.map` in the same directory |
| Rice WGS | `~/chr_{2,3}.conca.bcf` and indexes, `../rice-data/chr{2,3}.vcz.zip` |
| Rice inference | `../rice-data/run/dev/` including panel.json and runs chr2-left-t24, chr2-right-t40, chr3-left-t34, chr3-right-t30 |
| Rice donor panels | Verify result.trees, ancestor-checkpoint, samples.tsv, site_to_vcz.npy and run.toml for each arm against the prototype |
| HDRA | `../rice-arg-prototype/provenance/hdra/` has pair IDs, download checksums and conversion code. Use the checked GEO matrix directly |
| sc2ts ARG | `~/sc2ts_viridian_v2.2.trees.tsz` |
| sc2ts alignment | `~/viridian_mafft_2024-10-14_v1.vcz.zip` |
| Beagle | `/tmp/fc/beagle.jar` and `../rice-arg-prototype/work/beagle.jar`. Verify build and hash before selecting one |

Both sc2ts archives passed ZIP integrity checks. Their SHA-256 values are

```text
b9e3dba1cd4f159588e3fb7b2bb94c43d081086e7cdf1d79d9a2b262ed5a813b  sc2ts_viridian_v2.2.trees.tsz
f1e4b8ff64172f0ea6a84de13ab071b40a04a62069f21a7b11ca829546c48cd7  viridian_mafft_2024-10-14_v1.vcz.zip
```

## Intended repository structure

Keep paper.tex, paper.bib, Makefile, pyproject.toml and uv.lock at the root.
Use a flat src/ directory. Group input preparation in prepare.py, shared
data access and metrics in common.py, experiments in viterbi.py, imputation.py
(including phasing and joint inference) and threading.py, the comparator in
beagle.py, aggregation in summarise.py and all plotting in plot.py.

Use data/ for local inputs and scratch, plot_data/ for compact committed
CSVs, figures/ for rendered figures and tests/ for fast fixture-based tests.
The default make target builds the paper. Provide separate figure, test,
preparation and per-application reproduction targets. Document all commands
as they become available.

## Queue and review checkpoints

The numbered queue in src/pipeline.py covers all five panels and the
prespecified windows on four rice arms. Jobs 1–10 have finished. Job 11
uses the first 10,000 chromosome 2 left sites. Record completion of the
remaining batches in data/work/queue.jsonl and review before adding rows.
Temporary or failed work must never appear as an observed zero in a figure.
For every rice arm check consecutive entries of samples.tsv have the same
sample and individual with phases 0 and 1 before exporting a Beagle VCF.
This check passed for all four original files on 18 December.

An independent review checked the two smallest Canadian panels against
the manuscript. It found an issue with undefined estimates inheriting
values from a larger group. This was corrected and regression tested
before analysing the real HDRA subset. Any pooled rice uncertainty should
combine sufficient statistics by accession across arms before resampling.

**First rice comparison complete (job 11).** The draft includes the first
10,000 sites of chromosome 2 left for four masked targets. The two
historical single-query pilots are diagnostics only. The tmux session
`report-queue` on the original VM waits for the remaining staged data
checks, then runs jobs 12–42. Inspect data/work/queue.log and queue.jsonl.
The final local output goes to data/work/summary for review. These files
and all raw measurements are disposable until pushed. On a replacement VM
follow README.md from the beginning with the same input manifest.

**Input audit.** All source files are staged. The real-array QC command
verified exclusion and donor pairing on every arm and counted 451 markers
across the four initial windows. inputs.sha256 lists the exact snapshot.
Full regeneration remains intentionally untested. Both historical matcher
pilots loaded their full references. The first query in each case had a
zero-error path, so avoid generalising from those timings.
