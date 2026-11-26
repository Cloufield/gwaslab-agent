# LD proxies

An LD proxy stands in for a variant that is missing from a study or a lookup: a nearby
variant in high LD (r² from a reference VCF) with it.

See [Linkage disequilibrium](calculations/linkage-disequilibrium.md) for the
LD formula, missing-call behavior and matrix conventions. To read or write a
precomputed matrix, see [Genomic data I/O](GenomicIO.md).

| Op | Input | Returns |
|---|---|---|
| `get_proxy` | one `Sumstats` | the sumstats rows in LD with each listed variant, with `RSQ` and `LD_REF_VARIANT` |
| `extract_with_ld_proxy` | `SumstatsMulti` | the listed variants from the aligned table, with a proxy where a variant is missing |

Both read genotypes with scikit-allel and need `tabix` on `PATH` (or `tabix=`). The reference VCF must be bgzipped, tabix-indexed and on the same build as the
sumstats; download one with `gl.download_ref("1kg_eas_hg19")` (see
[Download](Download.md)).

## Proxies in one study

```python
import gwaslab_agent as gl

s = gl.Sumstats("bbj_t2d_hm3_chr7_variants.txt.gz", fmt="gwaslab", build="19")
s.basic_check()

vcf = gl.get_path("1kg_eas_hg19")
proxies = s.get_proxy(snplist=["7:127253550_C_T"], ref_path=vcf,
                      window_kb=500, ld_threshold=0.8)
```

```
                  SNPID  CHR        POS      EA NEA  ...             P       RSQ   LD_REF_VARIANT
0       7:127253550_C_T    7  127253550       C   T  ...  4.101000e-74  1.000000  7:127253550_C_T
2  7:127609781_AAAAAC_A    7  127609781  AAAAAC   A  ...  1.027000e-61  0.866476  7:127253550_C_T
1       7:127258384_C_T    7  127258384       C   T  ...  3.101000e-73  0.815242  7:127253550_C_T
```

Rows are sorted by `RSQ`; the variant itself (r² = 1) is included when it is in the
sumstats. `include_all=True` also returns reference variants in LD that are not in the
sumstats (their statistics are empty). `out="proxies.tsv"` writes the table.

## Proxies across studies

`SumstatsMulti.extract_with_ld_proxy` looks up variants (for example the lead variants of
study 1) in the aligned table of all studies. A variant that is not in the table is
replaced by the first variant of the table within `window_kb` whose r² with it exceeds
`ld_r2`; proxies carry `LD_REF_VARIANT` and `RSQ`.

```python
multi = gl.SumstatsMulti([discovery, replication], names=["discovery", "replication"])
leads = discovery.get_lead(sig_level=5e-8)
table = multi.extract_with_ld_proxy(variant_ids=list(leads["SNPID"]), vcf=vcf,
                                    window_kb=100, ld_r2=0.8)
```

## Command line

```bash
gwaslab-agent analysis get-proxy --in t2d.gsf --snplist 7:127253550_C_T --ref-path EAS.hg19.vcf.gz --out proxies.tsv
gwaslab-agent analysis extract-with-ld-proxy --in discovery.gsf --in replication.gsf \
    --variant-ids 7:127253550_C_T --vcf EAS.hg19.vcf.gz --out lookup.tsv
```

Parameters: [get_proxy](reference/analysis.md#analysisget_proxy),
[extract_with_ld_proxy](reference/analysis.md#analysisextract_with_ld_proxy).

!!! note "Changes from v4"
    `get_proxy(vcf_path=...)` is `get_proxy(ref_path=...)`.
