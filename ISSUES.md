# Issues for Jerome

The log tracks decisions needing input,
their consequences and any work that can continue independently.

## Investigations

- **Threading, 18 December 2026.** At the benchmark freeze upstream tsls
  supports diploid marginal inference but lacks paired posterior traceback.
  Distinguish the illustrative placement of inferred calls from a draw
  of paired paths. Revisit if the upstream API changes.

## Action requested

- **Rice WGS provenance, 18 December 2026.** Please supply a citation,
  download URL or access statement for the phased 19,035-accession
  chr_2.conca.bcf and chr_3.conca.bcf files. The BCF headers identify
  SHAPEIT5 but do not establish a public source. Local runs can proceed.
  An external reader needs access to the exact starting files.

## Resolved

- The GEO matrix matched its published input manifest checksum. All 50
  paired sample names were present, and an extraction pilot recovered
  174 typed markers in the first 10,000 sites of chromosome 2 left.

## Benchmark failures

- **Rice chromosome 2 right, 18 December 2026.** Jobs 24 and 36 stopped
  during Beagle phased imputation and real HDRA joint inference respectively.
  Beagle reported a window with one position at 13,678,877 bp. The remaining
  independent jobs completed, including the 100,000-haplotype panel. The
  checkpoint guard withheld aggregate pushes after job 21. Preserve the
  original mask and inspect the map and Beagle window settings before
  retrying. No action from Jerome is needed for diagnosis.

## Expanded series

- The v2.2 archive question is resolved by the decision to use
  [Viridian v2.3](https://zenodo.org/records/23565250) for the new work.
  Its downloaded MD5 matched b55ccbfe4fe33a1acc92a6f80561a314.
  Earlier v2.2 pilots remain labelled separately.
- The previous checkpoint logic withheld completed Canadian work after
  unrelated Beagle failures. All Canadian panels have now been rescored
  independently and checked against PR 49.
