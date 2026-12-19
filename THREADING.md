> Deferred. This historical implementation has no active jobs or manuscript section.

# Threading a diploid

`src/threading_demo.py` adapts the frozen-reference placement and terminal
corrections in the [rice prototype](https://github.com/jeromekelleher/rice-arg-prototype/blob/78925362dc08f1374c99ca483164bc9dc931c8e9/experiments/thread.py).
Use complete binary truth in tskit allele order, one row per site and
two columns. Both alleles must occur in the reference site's state list.
The two new leaves have time one unit below the youngest reference node.
This is an ordering convention for copying from contemporary samples.

- **wgs** matches each phased sequence with conserving Viterbi.
- **prephase** passes the array counts to rank-four conserving diploid
  inference, matches the two inferred phased arrays with Viterbi and inherits
  all untyped alleles directly from the paths.
- **joint** uses the same paths and encodes the joint solver's marginal
  modal genotype at each hidden site via the fewest terminal edits. For an
  ambiguous heterozygote, place allele 1 on the second homolog. These are
  point estimates projected onto paths. The implementation does not draw
  paired posterior paths.
- **stochastic** compares dense deterministic matching with seeded optimal
  traceback using seeds twice the draw number and twice that number plus
  one. Reconstruct both log weights including obligatory switches when a
  node vanishes between sites. Count site–homolog assignments that change
  parent and sum symmetric differences of breakpoint sets per homolog.
  Time includes the control and checks. Local ties can yield distinct
  placements of equal weight. Their frequencies do not estimate posterior
  support. A secondary criterion could favour a placement with fewer edges.

All modes add terminal mutations to restore observed alleles, recompute
mutation parents, decode both new leaves and check the intended calls.
The fixture test also verifies complete donor genotype preservation.
Report hidden hard-call RMSE as the square root of total squared genotype
error divided by the number hidden, only where that denominator is positive.
