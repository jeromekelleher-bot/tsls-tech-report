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
