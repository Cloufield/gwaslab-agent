# Checking if lead variants are novel

Use `Sumstats.get_novel()` to compare lead variants against reported loci by physical
distance. The result depends on the known-locus reference, its phenotype and build,
and the comparison window.

## Compare against a local reference

Prepare a whitespace-delimited table with integer `CHR` and `POS` values in the same
genome build as your GWAS. Use 23, 24 and 25 for human X, Y and MT. Optional columns
include `SNPID`, `PUBMEDID`, `AUTHOR` and `EFOID`. To build the reference from Catalog
associations, follow the [GWAS Catalog query workflow](GWASCatalogAPI.md).

=== "Python"

    ```python
    from pathlib import Path
    import gwaslab_agent as gl

    sumstats = gl.Sumstats("my-grch38-sumstats.tsv.gz", fmt="auto", build="38")
    result = sumstats.get_novel(
        known_path=Path("t2d-catalog-known-grch38.tsv"),
        sig_level=5e-8,
        window_kb=500,
        novel_window_kb=1000,
        out=Path("novelty.tsv"),
    )
    ```

=== "CLI"

    ```bash
    gwaslab-agent annotation get-novel --in grch38.gsf \
      --known-path t2d-catalog-known-grch38.tsv --novel-window-kb 1000 --out novelty.tsv
    ```

The default first extracts lead variants at `P < 5e-8` using a 500 kb window. Set
`if_get_lead=False` if the input already contains the leads you want to compare. A lead
is marked novel when it is farther than `novel_window_kb` from the nearest reference
locus on the same chromosome. Set `only_novel=True` to keep only those leads. If you
provide `group_key`, include that column in both tables.

| Output column | Meaning |
| --- | --- |
| `NOVEL` | Whether the lead is beyond the distance threshold for the selected reference. |
| `DISTANCE_TO_KNOWN` | Signed distance in base pairs to the nearest known locus on the same chromosome, when available. |
| `LOCATION_OF_KNOWN` | Relative position of the known locus, when available. |
| `KNOWN_ID` | ID of the selected reference variant when the reference contains `SNPID`. |

## Query a Catalog trait directly

For a live comparison, pass current EFO or MONDO IDs or trait names via
`efo`. GWASLab sends supported ID prefixes as `efo_id` and names as `efo_trait`. Verify
each requested ID against the Catalog before interpreting the output. For type 2
diabetes mellitus, use `MONDO_0005148`.

```python
result = sumstats.get_novel(
    efo=["MONDO_0005148"],
    show_child_traits=False,
    use_cache=False,
    novel_window_kb=1000,
)
```

A failed or incomplete lookup, or an unrecognized trait, stops the operation. A
completed query for a valid trait can produce zero known loci under the selected
filters. In that case all extracted leads are marked novel against the empty
reference. Use the [local reference workflow](GWASCatalogAPI.md#compare-lead-loci-against-a-validated-reference)
to inspect and keep the exact coordinates used for comparison.

The live `efo` route includes ontology descendants by default. Set
`show_child_traits=False` to restrict the lookup to direct annotations. It uses the build on the
`Sumstats` object and requires GRCh37 or GRCh38. For GRCh37 input, GWASLab lifts coordinates to GRCh38 before the
comparison, and output coordinates are in GRCh38. The local `known_path` route expects
matching builds on input. `sig_level` applies to lead extraction and to the associations
queried through the live route. When supplying a local file, apply the Catalog P-value
filter when preparing that file.

For the live route, `size` sets the API page size (default 200). Leave `sort` unset to
avoid the API's sorted-pagination issue. Use `catalog_query` for extra filters such as
`{"extended_geneset": True}`. `page`, `efo_id`, `efo_trait`, `rs_id`,
`show_child_trait` and `show_child_traits` are reserved.

## Cache and troubleshooting

The live route uses date- and query-specific JSON cache files if `use_cache=True`
(default). `cache_dir` defaults to the current directory. Only successfully completed
lookups are cached. The cache version separates results fetched before the child-trait
query parameter was corrected. Use `use_cache=False` to query the current Catalog release directly.
Local reference files are read directly.

[Full Python and CLI parameters](reference/analysis.md#analysisget_novel) · [GWAS Catalog REST API v2](https://www.ebi.ac.uk/gwas/rest/api/v2/docs/reference)
