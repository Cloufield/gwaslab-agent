# Liftover

GWASLab converts the 1-based `CHR` and `POS` coordinates in a study using UCSC chain files. GRCh37 ↔ GRCh38 uses the chains shipped with GWASLab. Pass `chain_path` and the target build to use a different chain.

```python
study.liftover(to_build="38")
study.check_ref(ref_path="GRCh38.fa")
study.flip_allele_stats()
```

Use the FASTA for the **target build** to check the alleles after moving the coordinates. The reference check reports how many variants it compared and how many were skipped because their chromosomes were absent from the FASTA.

## Recovering unmapped GRCh37 positions

Set `bridge_chain=True` to try the UCSC bridge chain for eligible GRCh37 positions without a usable primary mapping to GRCh38. GWASLab downloads and caches the auxiliary chain when it needs it. The log reports the primary mapped, bridge recovered and final unmapped counts.

```python
study.liftover(to_build="38", bridge_chain=True)
```

```bash
gwaslab harmonize liftover --in study.grch37.gsf --to-build 38 --bridge-chain --out study.grch38.gsf
gwaslab run liftover --in study.grch37.gsf --set to_build=38 --set bridge_chain=true --out-dir lifted
```

## Mapping rules

GWASLab selects the highest-scoring chain block for each source position. Mappings to a different chromosome or an alternate contig are treated as unmapped. When distinct source positions land on the same target position, both rows remain available for downstream allele checks. The log counts those shared target positions separately from source positions that hit multiple chains.

By default `filter_by_status=True` attempts rows with valid chromosome and position STATUS. `remove=False` retains failed attempts with missing coordinates. With zero eligible rows the input build is preserved. If skipped rows retain source coordinates alongside converted rows, the study build is marked unknown and each row keeps its own build status.

## How liftover works

1. **Index the source blocks.** For each chromosome, sweep the starts and ends of the ungapped chain blocks to split their overlaps into disjoint intervals. Store the highest-scoring block for each interval and flag intervals covered by multiple chains. Ties favor the earlier block start, then file order.
2. **Look up a chromosome at a time.** Encode chromosome labels as integers and convert input positions to zero-based coordinates. NumPy's `searchsorted` finds the candidate interval for every position in the batch. Checking the interval end rejects positions in gaps.
3. **Calculate target positions.** Add the offset within the winning block to its target start. For a reverse-strand block, reflect that coordinate using the target sequence length. Convert the result back to one-based coordinates before writing `POS`.

For example, if source blocks `[10, 20)` and `[15, 25)` overlap, the index splits their union into `[10, 15)`, `[15, 20)`, and `[20, 25)`. The middle interval stores the higher-scoring block and a multiple-hit flag. This resolves block priority once during indexing so the batch lookup can reuse it for every point in that interval.

### Performance on EAS PUD summary statistics

On the same 13,836,101-row GRCh37 → GRCh38 dataset, with the bridge disabled, both versions retained 13,827,625 rows.

| Timed work | Standalone engine in GWASLab | Built-in engine |
| --- | ---: | ---: |
| Chain indexing and coordinate mapping | 3.67 s | 0.48 s |
| Full in-memory liftover, including filtering and STATUS updates | 10.09 s | 2.12 s |

Timing started after the summary statistics were loaded and ended before saving.

See the [CLI and Python reference](reference/harmonize.md#harmonizeliftover) for parameters.
