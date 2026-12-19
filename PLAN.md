# Report plan • 19 December

## Question

How do time, memory and prediction quality change with reference size,
and what happens on inferred genealogies with measured array data?
Use one set of people per species. Change one aspect of the input at a
time. [PROTOCOL.md](PROTOCOL.md) defines the comparisons. [AGENTS.md](AGENTS.md)
defines the checks before starting work or publishing results.

## Study designs

| Question | Hold fixed | Change |
| --- | --- | --- |
| Canadian scaling | 50 diploids, chromosome 20, site order, allele coding, map, mask, algorithm and settings | Number of reference haplotypes |
| Rice prediction | 50 paired WGS/HDRA accessions, arm, interval, reference, settings, scoring sites | Which observations the method receives |
| Engine comparison | Identical reference, queries, observations and switch odds within each setting | Released tsinfer 0.5.1 versus tsls |
| Sensitivity | Same targets and data as the corresponding primary analysis | One specified parameter or scoring exclusion |

Run Viterbi on dense haplotypes, imputation on phased arrays, phasing
on dense genotypes with phase removed, and joint inference on unphased
arrays. In rice compare synthetic and measured arrays directly on the
same accessions. Keep viral matching separate. Threading, placement
and stochastic traceback are deferred. They have no jobs or report section.

## Execution and acceptance

1. **Validate once per cohort.** Check sample identity and order, paired
   homologues, donor exclusion, site order, allele labels and typed mask.
   Keep the existing Canadian subsets, inferred rice references, ancestor
   checkpoints, compressed donors, genetic maps and viral inputs.
2. **Carry forward compatible work.** Retain 50-diploid Canadian Viterbi
   through 1M and completed rank-four predictions. Finish phasing at 10K
   and all three prediction tasks at 100K. Retain the paired rice HDRA
   measurements, assay QC and viral comparisons. Keep the original PR 49
   reproduction solely as historical validation. Exclude all smaller
   target batches from figures, tables and interpretation.
3. **Replace changed inputs.** Recreate rice phased and unphased synthetic
   arrays and dense WGS from the paired accessions. Repeat prediction
   for both engines and the WGS and masked ancestor replays. Use the same
   target order across arms. Never mix donor or prototype tuning queries
   into a timing or accuracy series. Repeat Canadian rank two and eight
   sensitivity at 10, 1,000 and 10,000 donors with the same 50 diploids.
   Reuse rank four. No Beagle rank sweep.
4. **Order by cost.** Run quick input checks, short matched comparisons
   and inexpensive rank settings first. Finish each 100,000-site rice
   comparison before extending to whole arms. Stage larger replays and
   full-arm solves last. Record failures independently. Prior sparse NAM
   failures need memory diagnosis before scaling up. Do not silently
   replace a map, drop a target, or truncate a region to obtain a result.
5. **Score and report.** Pair by arm, interval, individual and method.
   Include the 41-accession sensitivity from existing predictions, plus
   within-method differences between measured and synthetic arrays.
   Check denominators and unresolved intervals. Label coverage and
   uncertainty in every caption. Audit every result against the CSVs.
   Keep Methods separate from Results. Build offline and run all fast tests.

## Handoff

Use branch `run-checkpoints` and [draft PR 4](https://github.com/jeromekelleher/tsls-tech-report/pull/4).
The earlier manuscript is frozen in PR 3. See [ISSUES.md](ISSUES.md)
for failures and provenance gaps. The live queue writes data/work/schedule.log
and per-stage records under data/work/expanded. Check actual stage markers
and the remote before resuming. Publish only validated aggregate results.

### Transition checkpoint

At the changeover, 65 compatible completed stages were retained. The
10,000-donor Canadian phasing solve is allowed to finish under its original
worker. At the stage boundary its completed artifacts can also be retained
after verification. Recompute any incomplete scores with the active queue.
The earlier worker fingerprint is recorded in source_series. The local
wrapper uses a one-time migration and resumes the same tmux session.

Keep the dedicated rice imputation figure out of the default build until
both methods have evaluated the paired cohort on all four arms. The
`rice` plot command checks for these cells. Restore the rice part of the
matching figure after both engines complete paired comparisons. Review
the new 100,000-site joint contrasts before replacing the short HDRA
table. Do not mix the 10,000-site measurements with longer intervals.
