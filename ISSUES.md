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
- **Rice genotypes before phasing, 20 December 2026.** Please ask for the
  calls made before phasing for the 50 paired accessions. The BCFs come from
  SHAPEIT5 phase_rare v1.1 and have no missing calls at any site, so some
  truth genotypes were probably imputed. The headers omit any earlier steps.
  With the original calls we can score only observed genotypes from saved
  predictions. Until then the rice differences between methods are
  provisional, and rice phase scores measure agreement with SHAPEIT5.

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

## 19 December 2026

- Four chromosome 2 left Viterbi comparisons exceeded the 12 GiB process
  group limit. The systemd journals confirmed OOM kills for the masked WGS
  and observed HDRA triplets on the NAM map at both mismatch probabilities
  (1e-20 and 1e-8). The jobs ended before paired results were written.
  The logs cannot identify the precise allocation responsible. Dense WGS
  completed with this map, and all three inputs completed with constant
  recombination. Keep these conditions distinct. Diagnose with individual
  queries and separate engine measurements before repeating larger batches.
- The 100,000-site rice imputation comparison finished on all arms.
  The highest tsls process peak was 9,752 MiB on chromosome 2 right.
  Check memory use during whole-arm work. Preserve the full interval when
  reducing batch size. No decision from Jerome is needed at present.

### Parallel restart on 19 December

- Six 100,000-site rice tsls stages hit their 7 GiB scope limit during
  concurrent reference extraction. The systemd journal confirms OOM kills
  for dense phasing and both joint inputs on 2R and 3L. Initial logs are
  under data/work/diagnostics/startup. Verified 37,870 reference haplotypes
  and paired WGS positions for both prefix lengths on all four arms.
  Uncached prefix solves now reserve 16 GiB. Retried all six using the
  verified cache, preserving settings and cohort. Check final markers.
- Separate 40 GiB single-query probes on 2L test each engine, sparse
  input and mismatch on the NAM map. The tsls probes all peaked below
  5 GiB RSS. Legacy probes are in progress. The local tsls-probe-gate
  service checks data/work/diagnostics for both peaks and matching scores
  within 1e-8 before releasing each corresponding sparse NAM condition.
  Inspect any remaining holds after probes finish. Later batches require
  the preceding batch to succeed. Diagnostic runs do not enter the CSVs.

### Viridian extensions on 19 December

The first nine-query extensions at penalties 3 and 4 (offset 3) hit
the 12 GiB scope limit. The user journal lists OOM kills at 12:19 and
12:28 UTC. Penalty 2 completed all 100 queries. Preserve failure logs
and retry at 28 GiB before admitting either chain's later batches.
All four single-query sparse NAM checks finished with matching log
scores. Their diagnostic scopes have exited.
