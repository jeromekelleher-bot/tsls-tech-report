# Expanded French Canadian benchmark

Start from the downloaded chromosome 20 archive and the existing PR 49
inputs in `data/canadian/`. The extension uses `simulated_chrom_20.ts.tsz`,
`10.trees`, `order.npy` and `test.npz`. It never reruns the simulation or
replaces an existing panel. The original four-pair comparison remains
reproducible with its original ascertainment and mask.

Run these jobs separately on an idle host. On the 15 GiB Linux VM the
following commands give each job a 12 GiB hard memory limit. A failed
job can leave a partial output. Only a successful run installs the final
file, and rerunning refuses to replace it.

```sh
systemd-run --user --scope -p MemoryMax=12G -p MemorySwapMax=0 \
    /usr/bin/time -v uv run --locked python -u src/prepare.py --expand targets
systemd-run --user --scope -p MemoryMax=12G -p MemorySwapMax=0 \
    /usr/bin/time -v uv run --locked python -u src/prepare.py --expand million
```

The archive has 56,845,239 edges and 16,259,215 mutations. The script
selects markers before loading edges. It simplifies directly to either
100 target haplotypes or the million reference haplotypes and never
constructs the full reference genotype matrix. Both runs decode only
small subsets for validation. Whole-chromosome simplification preserves
copying states across interval boundaries.

## Selection and validation

The sample permutation groups homologues. The first 16 entries are the
original eight reserved diploids. Entries 16 through 1,000,015 inclusive
form the largest reference. Smaller references retain the same nested
prefixes. Entries 1,000,016 through 1,000,099 supply 42 more target pairs.
The script verifies diploid pairing and disjointness and checks the first
16 target haplotypes against the original truth.

A site with a single mutation in the original benchmark can have additional
mutations in the archive. Keep a common set of original sites at which all
archive states belong to the same ancestral and derived allele pair as in
the ten-haplotype panel. Keep compatible recurrent and back mutations and
their parent relationships. This criterion applies before sampling and
before any method is scored. Subset the existing array mask and genetic
coordinates without redrawing markers.

- `test100.npz` contains positions, mask, map and truth in the same format as
  `test.npz`, plus `target_nodes` in original archive order of identity
  (columns follow the selection above) and `indices` mapping retained rows
  back to the original site list.
- `1000000.trees` contains the retained sites in mask order. The script
  verifies them against the target file and compares the first ten
  haplotypes with the ten-haplotype reference.
- For the extended series on existing panels, subset their original sites
  in memory using `indices`. Verify position equality before scoring and
  report the retained counts alongside the original PR 49 counts.
