# Build and alleles

Read for coordinate conversion, rsID lookup, reference harmonization, or allele
alignment between studies.

## Establish the coordinates

- Use the study's documented assembly and cross-check it against GSF metadata and
  any supplied reference. The v5 build codes are `19` for GRCh37/hg19, `38` for
  GRCh38/hg38, and `99` for unknown. Treat a filename or column suffix as a clue.
- When coordinates are available and the build is unknown, use `ops.infer_build`
  and review the HapMap3 match evidence and resulting build. Resolve a tie, weak
  evidence, or disagreement with the study metadata before a build-dependent op.
- If only rsIDs are present, use `harmonize.rsid_to_chrpos` with a verified
  coordinate lookup for the intended build. For the reverse direction, use
  `harmonize.assign_rsid` once positions and alleles are valid. Coordinate lookup
  and rsID assignment are separate from allele alignment.

```bash
gwaslab-agent harmonize infer-build --in study.gsf --out inferred.gsf
gwaslab-agent describe harmonize.rsid_to_chrpos
gwaslab-agent describe harmonize.assign_rsid
```

## Align alleles and handle liftover

- Inspect `EA`, `NEA`, effect measures and `EAF` in the
  [column definitions](../columns.md). Check the input format before equating
  effect allele with ALT or interpreting a reported frequency as EAF. Run
  [basic check](../tasks/basic-check.md) if input notation or STATUS is unreliable.
- For reference harmonization, match FASTA and any dbSNP or frequency VCF to the
  build. Check allele direction and the population and allele represented by the
  frequency field. Review ambiguous palindromic SNPs and indels, especially near
  frequency 0.5. Report unresolved variants and apply filters only as needed for the
  intended analysis.
- Use GWASLab's allele-alignment operations so allele swaps can update signed
  statistics and effect-allele frequencies together. Verify the alignment using
  STATUS, match counts and warnings. For study-to-study comparisons see
  [multiple studies](../tasks/multiple-studies.md).
- Use the correct source-to-target chain for `harmonize.liftover`. Check the
  default handling of unmapped rows, then record the resulting build, retained
  variants and failures. Liftover changes coordinates. Recheck or re-harmonize the
  alleles against target-build references before an analysis that needs alignment.

See [reference data](reference-data.md) for paths and possible downloads.
