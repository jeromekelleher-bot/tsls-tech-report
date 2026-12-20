# Canadian phase continuity and rice prediction cost

Investigation of the fixed predictions at report commit 9b41156 and
[tsls c3bcc60](https://github.com/tskit-dev/tsls/blob/c3bcc601dea2d000507b11c117b9190e15c65b78/lib/hmm.c).
Run `uv run python src/diagnostics.py "$(cat data/work/handoff/pinned)"`
with the private inputs and pinned outputs. The audit checks switches,
heterozygote counts and globally oriented Hamming error against the saved
scores. It does not change predictions, scoring intervals or the paper.

## One Canadian phase decision affects both chromosome arms

The largest gap between retained sites spans 25,599,840 to 29,403,794 bp.
Every Canadian prediction panel has an **edgeless tree** on
[25,600,000, 29,400,000). The map advances only 0.0762 cM between
these sites, but continuity requires a state to be present in every
intervening tree. In `arg_move` every state breaks. The conserving
transition then gives every destination weight 1/n regardless of source.
Even sample IDs present on both sides lose their copying history.

Consequently either orientation of the right arm has equal probability
conditional on the left. The decoder compares the probability of equal
orientation with 0.5. Ties and roundoff can decide this link. Validation
on the first target at 10 and 1,000 donors gave 0.5 to within one unit
of floating-point roundoff for both tasks. Increasing rank cannot recover
information lost by the exact transition. Beagle receives continuous
haplotype columns and a genetic map, with no tree break supplied.

| Donors | Task | Hamming %, tsls / Beagle | Switch across gap, tsls / Beagle (of 50) | tsls targets with only this switch | Their errors / all tsls errors |
|---:|---|---:|---:|---:|---:|
| 10,000 | Dense | 27.72 / 13.66 | 26 / 0 | 6 | 97,684 / 526,612 |
| 10,000 | Joint | 28.15 / 14.29 | 28 / 0 | 6 | 19,153 / 107,206 |
| 100,000 | Dense | 26.33 / 3.42 | 29 / 0 | 23 | 376,016 / 500,147 |
| 100,000 | Joint | 26.76 / 3.90 | 28 / 0 | 24 | 77,381 / 101,925 |

The link joins the last informative heterozygote before the gap to the
first after it. One switch here misorients the smaller set of heterozygotes
after a global flip. At 100,000 donors the final column alone accounts for
75–76% of errors. At 10,000 many individuals have additional switches,
so this accounting cannot assign the entire difference to the gap.
The [original table](plot_data/pinned/derived/predictions.csv) also shows
that the gap between methods is small at 1,000 donors. Independent arm
orientation would change the endpoint. Carrying sample states through
an empty tree would change the model or input representation.

## Rice prediction

The [pinned timings](plot_data/pinned/timings.csv) for the first 100,000
sites on each arm use 37,870 reference haplotypes. For the twelve synthetic
and dense tsls batches, CPU time is within one second of wall time, indexing
takes under a second and solving takes over 99.9% of wall time.

| Arm | Typed | Mean child edges on mutation paths | Imputation s/haplotype | Dense s/diploid | Joint s/diploid |
|---|---:|---:|---:|---:|---:|
| 2L | 1,840 | 175.8 | 25.23 | 85.00 | 52.29 |
| 2R | 1,080 | 308.6 | 35.44 | 123.57 | 73.03 |
| 3L | 1,693 | 205.2 | 29.03 | 108.84 | 87.76 |
| 3R | 1,372 | 222.1 | 35.27 | 135.96 | 92.28 |

At each site count all children of nodes on the union of paths from
mutations to roots, including siblings off those paths. This measures a
part of the work in `arg_order`. Topology changes can open additional
paths. On 2R even the mutation paths alone entail about 31 million child
visits per traversal for one query. A sparse mask reduces observations,
but `arg_smooth` still processes every site, replays the forward pass
from checkpoints and computes backward overlaps for hidden predictions.
Rank four can require eight columns and a 9 by 9 overlap per active node.
The array density alone is therefore a poor predictor of tsls cost.

Linux perf user CPU samples provide a separate implementation check.

* An 18 s sample at 79 Hz during validation of the first 2L haplotype
  found 17.7% in arg_compose, 15.7% in arg_order, 13.5% in arg_pull_node,
  11.7% in arg_save and 9.7% in arg_collect. Its probabilities matched
  the saved 100,000-site prediction exactly.
* A concurrent 30 s sample at 49 Hz of the running 3R dense and 2R
  synthetic joint whole-arm workers gave about 15% in arg_cross, 14%
  in arg_apply, 11% in arg_pull_node, 10% in arg_collect and 16% in
  memory copy routines combined across both processes. These snapshots
  locate work and do not estimate whole-job speedups.

### Engineering priorities with the model fixed

1. Reuse topology traversal and mutation instructions across a small batch
   of independent queries. Generate the instructions a block at a time
   to bound memory. Keep each query's values, merge order and scale factors
   separate. A cached index alone still repeats the traversal.
2. Avoid scanning every sibling of an opened node by maintaining grouped
   sums and lazy transforms for untouched children. Any grouping nodes
   must be internal bookkeeping with zero donor mass and no effect on n.
   Preserve isolation across intermediate trees, including empty trees.
3. Specialise the width-one and width-eight operations and pack diagonal
   maps in the undo log when no phase mixing occurred. Missing observations
   still require transitions, lost mass handling and posterior output.

These are unbenchmarked proposals. Validate against the locked implementation
on small fixtures, including changing trees, high-degree nodes and the
Canadian reset. Compare normalisers, allele and genotype probabilities,
same-phase probabilities and decoded calls, investigating any changed tie.
Keep the reference, map, mask, rank and model fixed. Compare CPU, elapsed
time and peak memory under matched load before claiming a gain.
