# Liftover

GWASLab converts the 1-based `CHR` and `POS` coordinates in a study using UCSC chain files. GRCh37 ↔ GRCh38 uses the chains shipped with GWASLab. Pass `chain_path` and the target build to use a different chain.

```python
study.liftover(to_build="38")
study.check_ref(ref_path="GRCh38.fa")
study.flip_allele_stats()
```

Use the FASTA for the **target build** to check the alleles after moving the coordinates. The reference check reports how many variants it compared and how many were skipped because their chromosomes were absent from the FASTA.

The step record of `liftover` names the chain that was read under `inputs`: `chain_path` (the shipped chain, or the one you passed) and, with `bridge_chain=True`, `bridge_chain_path`, each with its path and `blake2b` fingerprint. `study.history()` and `gwaslab-agent io history --in study.gsf` show them. A chain GWASLab chose is not added to the parameters, so a replay chooses the chain for the builds again.

## Recovering unmapped GRCh37 positions

Set `bridge_chain=True` to try the UCSC bridge chain for eligible GRCh37 positions without a usable primary mapping to GRCh38. GWASLab downloads and caches the auxiliary chain when it needs it. The log reports the primary mapped, bridge recovered and final unmapped counts.

```python
study.liftover(to_build="38", bridge_chain=True)
```

```bash
gwaslab-agent harmonize liftover --in study.grch37.gsf --to-build 38 --bridge-chain --out study.grch38.gsf
gwaslab-agent run liftover --in study.grch37.gsf --set to_build=38 --set bridge_chain=true --out-dir lifted
```

## Mapping rules

GWASLab selects the highest-scoring chain block for each source position. Mappings to a different chromosome or an alternate contig are treated as unmapped. When distinct source positions land on the same target position, both rows remain available for downstream allele checks. The log counts those shared target positions separately from source positions that hit multiple chains.

### Reverse-strand chain blocks {#reverse-strand-blocks}

A block that maps to the reverse strand of the target reverses the sequence. A
SNP lifted through it gets the complement of each allele (A↔T, C↔G) and adds
`fixed=rc` next to `fixed=lifted`. With a reverse block covering source
`[0, 100)` on a target sequence of length 1000, source `POS` 1 G/A becomes
`POS` 1000 C/T. A palindromic A/T SNP keeps the same allele pair, so check its
strand with the target reference.

An indel or other multi-base allele is left unmapped, with `build=unmapped`,
`chr=missing` and `pos=missing`. Its VCF-style position is the base before the
variant. On the reverse strand, that base is the complement of the source base after the variant,
which the study does not contain. For AT/A at source `POS` 10, the two
alleles span target positions 990–991. The left-anchored target record starts
at 990 for the insertion of T, or at 989 for the deletion of T. Its padding base
comes from source position 11 or 12, which only the target FASTA can supply. The log
reports the number of such variants. Lift them with a tool that reads the
target FASTA, such as `bcftools +liftover`, or normalize them against the
target reference after lifting their coordinates separately.

By default `filter_by_status=True` attempts rows with valid chromosome and position STATUS. `remove=False` retains failed attempts with missing coordinates. With zero eligible rows the input build is preserved. If skipped rows retain source coordinates alongside converted rows, the study build is marked unknown and each row keeps its own build status.

## How liftover works

1. **Index the source blocks.** For each chromosome, sweep the starts and ends of the ungapped chain blocks to split their overlaps into disjoint intervals. Store the highest-scoring block for each interval and flag intervals covered by multiple chains. Ties favor the earlier block start, then file order.
2. **Look up a chromosome at a time.** Encode chromosome labels as integers and convert input positions to zero-based coordinates. NumPy's `searchsorted` finds the candidate interval for every position in the batch. Checking the interval end rejects positions in gaps.
3. **Calculate target positions.** Add the offset within the winning block to its target start. For a reverse-strand block, reflect that coordinate using the target sequence length. Convert the result back to one-based coordinates before writing `POS`. Complement the SNP alleles of rows from reverse-strand blocks and leave the indels on those blocks unmapped (see [Reverse-strand chain blocks](#reverse-strand-blocks)).

For example, if source blocks `[10, 20)` and `[15, 25)` overlap, the index splits their union into `[10, 15)`, `[15, 20)`, and `[20, 25)`. The middle interval stores the higher-scoring block and a multiple-hit flag. This resolves block priority once during indexing so the batch lookup can reuse it for every point in that interval.

### Performance on EAS PUD summary statistics

On the same 13,836,101-row GRCh37 → GRCh38 dataset, with the bridge disabled, both versions retained 13,827,625 rows.

| Timed work | Standalone engine in GWASLab | Built-in engine |
| --- | ---: | ---: |
| Chain indexing and coordinate mapping | 3.67 s | 0.48 s |
| Full in-memory liftover, including filtering and STATUS updates | 10.09 s | 2.12 s |

Timing started after the summary statistics were loaded and ended before saving.

See the [CLI and Python reference](reference/harmonize.md#harmonizeliftover) for parameters.
