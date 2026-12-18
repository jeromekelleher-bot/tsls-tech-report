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
- **sc2ts reference v2.2, 18 December 2026.** The alignment matches
  [Zenodo 16314739](https://zenodo.org/records/16314739). The supplied ARG
  is v2.2 (MD5 `3d602bfe9502b27092288b76f68412f1`). The
  [public collection](https://zenodo.org/records/23565250) lists v2.3,
  v1.2 and v1 with different checksums. Please identify a public source
  for v2.2 or advise on archiving it. Use the supplied v2.2 for all
  measurements until then. No substitution has been made.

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
