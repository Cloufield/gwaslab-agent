# GWAS Catalog queries

Use the GWAS Catalog REST API v2 to look up curated associations by trait, rsID or study accession. To compare lead loci against the Catalog, fetch and validate the trait associations first, then pass a local reference table to GWASLab. Full genome-wide summary statistics are available separately for some studies. [GWAS Catalog programmatic access](https://www.ebi.ac.uk/gwas/docs/programmatic-access/rest-api/) · [Summary statistics](https://www.ebi.ac.uk/gwas/docs/methods/summary-statistics/)

The Python examples use GWASLab v5 with the `ref` extra (`pip install 'gwaslab-agent[ref]'`). Run the search, pagination and locus comparison blocks in the same Python session. They require internet access until the reference table has been saved.

## Find the trait identifier

Search the Catalog for the phenotype and check the returned names and IDs. A text search can match related traits such as age at onset. Use the exact ID for the association query and decide whether to include child traits.

```python
from gwaslab_agent.reference.gwascatalog.client import GWASCatalogClient

client = GWASCatalogClient(timeout=30)
traits = client.search_traits("type 2 diabetes mellitus", size=20)
print(traits[["efo_id", "efo_trait"]])
```

The current ID for type 2 diabetes mellitus is `MONDO_0005148`. Confirm a known ID with
`client.get_trait("MONDO_0005148")`. The historical diabetes ID `EFO_0001360` is no longer
recognized by that endpoint. Use `show_child_traits=False` for direct annotations only, or
`True` to include ontology descendants in the associations or studies query.
GWASLab maps the Python and CLI option to the singular HTTP parameter `show_child_trait`.
`get_novel()` and `gwascatalog_trait()` include descendants by default. Both trait lookup
methods use the v2 `/efo-traits` endpoint.
[REST API v2 reference](https://www.ebi.ac.uk/gwas/rest/api/v2/docs/reference)

## Preview associations, variants and studies

```python
from gwaslab_agent.reference.gwascatalog.client import GWASCatalogClient

client = GWASCatalogClient(timeout=30)
by_trait = client.get_associations(
    efo_id="MONDO_0005148", show_child_traits=False, page=0, size=5
)
by_variant = client.get_associations(rs_id="rs1050316", size=5)
by_study = client.get_associations(accession_id="GCST000001", size=5)

variant = client.get_variants(rs_id="rs1050316")
study = client.get_studies(accession_id="GCST90018727")
```

Association queries return a DataFrame, including an empty table for a successful
query with no matches. A single study or variant lookup returns a dictionary.
The `get_all=True` option verifies the full result and raises `NetworkError` if a
page remains unavailable or the returned records fail validation.

For each association, inspect `association_id`, `accession_id`, `p_value`, `efo_traits`
and `locations`. An rsID can have several associations across studies and phenotypes. Use
`association_id` to identify a Catalog record, and verify the study and phenotype before
comparing effects. Use `accession_id` to look up study metadata. The `extended_geneset`
option changes which genes are returned or matched by gene filters. [REST API v2 reference](https://www.ebi.ac.uk/gwas/rest/api/v2/docs/reference)

## Retrieve and validate all pages

Use `get_all=True` to request every page. The client follows Catalog pagination links,
checks the number of results and rejects duplicate association IDs. It retries transient
errors on the same page and honors short `Retry-After` intervals. If the server requests
a longer delay, retry the query after that interval. Keep API sorting unset during bulk
retrieval and sort locally after the checks pass. Server-side sorting can omit or repeat
records across pages. [Pagination and usage](https://www.ebi.ac.uk/gwas/docs/news/rest-api-v2-migration-guide/#pagination-and-api-usage)

```python
from datetime import datetime, timezone
from pathlib import Path
import json

import pandas as pd

query = {"efo_id": "MONDO_0005148", "show_child_traits": False}
associations = client.get_associations(**query, get_all=True, size=200)
snapshot = {
    "retrieved_at": datetime.now(timezone.utc).isoformat(),
    "query": query,
    "associations": associations.astype(object).where(associations.notna(), None).to_dict("records"),
}
Path("t2d-catalog-associations.json").write_text(
    json.dumps(snapshot, ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8"
)
print(f"{len(associations)} unique Catalog associations")
```

For a small pagination check, run
`client.get_associations(rs_id="rs1050316", get_all=True, size=10)`.
An empty result describes the selected filters on that release. Verify the trait ID,
the child-trait setting and any study or gene filters if the result is unexpected.
For a release-wide dataset, use a Catalog export and record the release date.
[Bulk access update](https://www.ebi.ac.uk/gwas/docs/news/rest-api-bulk-access-plans/) · [Release files](https://www.ebi.ac.uk/gwas/docs/file-downloads/)

For the significant mapped associations in a GWASLab object, use
`gl.gwascatalog_trait("MONDO_0005148", show_child_traits=False)` or
`gwaslab-agent annotation gwascatalog-trait --efo MONDO_0005148 --no-show-child-traits --out known.gsf`.
The result uses GRCh38 coordinates. `MAPPED_GENES` contains the Catalog's gene mappings.
Source-specific genomic context columns are empty because v2 association records do
not carry that information.

## Compare lead loci against a validated reference

The Catalog maps curated associations to GRCh38. The example below keeps significant
single-variant records with one usable point coordinate. The JSON snapshot retains all
records so you can inspect associations excluded from the coordinate comparison. Check
the number retained and use the same genome build for both input files. [Catalog genome build and mapping](https://www.ebi.ac.uk/gwas/docs/faq/)

```python
from pathlib import Path
import re

import gwaslab_agent as gl

sig_level = 5e-8
if associations.empty:
    raise ValueError("No Catalog associations to use as a reference")

eligible = associations.loc[
    pd.to_numeric(associations["p_value"], errors="coerce").lt(sig_level)
    & associations["multi_snp_haplotype"].eq(False)
    & associations["snp_interaction"].eq(False)
]
locations = eligible["locations"].map(
    lambda values: values[0] if isinstance(values, list) and len(values) == 1 else None
).astype("string")
known = locations.str.extract(
    r"^(?:chr)?(?P<CHR>[1-9]|1[0-9]|2[0-2]|X|Y|MT|M):(?P<POS>[1-9][0-9]*)$",
    flags=re.IGNORECASE,
).dropna()
known["CHR"] = known["CHR"].str.upper().map(gl.get_chr_to_number()).astype("int64")
known["POS"] = known["POS"].astype("int64")
known = known.drop_duplicates().sort_values(["CHR", "POS"])
if known.empty:
    raise ValueError("No significant Catalog records with a usable single-variant location")

known_path = Path("t2d-catalog-known-grch38.tsv")
known.to_csv(known_path, sep="\t", index=False)
print(f"{len(known)} unique loci from {len(eligible)} eligible associations")

sumstats = gl.Sumstats("my-grch38-sumstats.tsv.gz", fmt="auto", build="38")
novelty = sumstats.get_novel(
    known_path=known_path, sig_level=sig_level, novel_window_kb=1000
)
print(novelty[["CHR", "POS", "NOVEL", "DISTANCE_TO_KNOWN"]].head())
```

The `known_path` route compares the supplied coordinates as-is. If your GWAS is in
GRCh37, lift it to GRCh38 before using this reference file. Report the query, P threshold,
window size, retained locus count and Catalog release or retrieval date. `NOVEL=True`
means the lead lies outside the window of the selected known loci. It describes the
reference used for the comparison. [Novelty parameters and CLI](ExtractNovel.md)

For a direct live comparison, use `get_novel(efo=["MONDO_0005148"])` with a
`Sumstats` object whose build is set. The method stops on an unknown trait or a failed
or incomplete query, and caches only completed lookups. A confirmed empty reference
can still mark every lead novel. The `known_path` workflow above also saves the exact
reference one can inspect and reuse.

## Annotate variants already in a Sumstats object

Load a file that contains an `rsID` column, or map variant IDs to rsIDs before querying.
`get_associations()` uses the first 100 distinct nonmissing rsIDs. Select lead variants
or a small set of interest first. The method returns a summary and stores the fetched
association rows in `sumstats.associations`. When no associations are returned, the
summary is empty and `sumstats.associations` can be `None`.

```python
import gwaslab_agent as gl

leads = gl.Sumstats("lead-variants.tsv", fmt="auto", build="38")
summary = leads.get_associations(fetch_metadata=False)
full = leads.associations
if full is not None:
    columns = ["rsID_GCV2", "associationId_GCV2", "efo_traits_GCV2",
               "EA_GCV2", "BETA_GCV2", "BETA_UNIT_GCV2", "OR_GCV2", "P_GCV2"]
    print(full.reindex(columns=columns).head())
```

The default format includes trait and study identifiers from the association response.
For full study or variant records, look up the selected accessions and rsIDs as shown
above. The `out` argument writes the method's summary table.

The summary selects the first association row returned for each queried rsID, keeping
its fields together even when some values are missing. For a specific study or trait,
select its association from `leads.associations` or the REST result.

### Interpret the reported effects

- `EA_GCV2` identifies a Catalog-reported effect allele belonging to the queried
  variant when it can be identified. The original allele arrays are retained.
- `BETA_TEXT_GCV2` carries the original β text. `BETA_GCV2` is the signed value in
  the reported `BETA_UNIT_GCV2`. The literal unit `unit` conveys no further scale
  information. A missing unit stays blank.
- `OR_GCV2` and `OR_TEXT_GCV2` hold the odds ratio and its reported text. An
  OR-only record has a blank β. Neither format estimates an effect from the midpoint
  of a confidence interval.
- `CI_LOWER_GCV2`, `CI_UPPER_GCV2` and `range_GCV2` retain the returned interval.
  The typed β and OR interval columns are populated only when the effect scale,
  bound order and point estimate agree. For example, a negative β with positive-only
  raw bounds keeps those bounds in the raw fields.
- `RAF_TEXT_GCV2` retains the Catalog risk/effect allele frequency text and any cohort
  qualifiers. The numeric `EAF_GCV2` column represents a usable Catalog frequency
  when the source provides a plain value between zero and one.

Compare numerical effect sizes only across compatible phenotype definitions,
scales and genetic models. The same parsing rules apply when
`use_gcv2_format=False`. [Catalog curation and effect definitions](https://www.ebi.ac.uk/gwas/docs/methods/curation/)

### Align effects with verified study evidence

The `GC_Beta_GL_EA` and `GC_OR_GL_EA` columns are blank by default. To populate
them, supply a local evidence TSV for your GRCh38 input. Verify the allele pair in
the original study, its orientation relative to the input GWAS, and the model
underlying the specific Catalog association. An rsID or a reference-genome allele
match alone cannot establish the orientation of a palindromic SNP.
[Catalog allele orientation](https://www.ebi.ac.uk/gwas/docs/faq/#why-does-the-risk-allele-sometimes-not-match-the-reference-genome)

| TSV columns | Values |
| --- | --- |
| `association_id`, `accession_id`, `rs_id` | Exact Catalog association, study accession and rsID. |
| `chromosome`, `position` | GRCh38 chromosome and position, matching both the association and the input row. |
| `catalog_ea`, `catalog_nea` | The Catalog-reported effect allele and the verified other allele in the study's reported orientation. |
| `input_ea`, `input_nea` | Effect and other alleles from the input row. |
| `strand_relation` | `same` when the two pairs use the same orientation. `reverse` when the reported Catalog pair must be complemented to match the input strand. |
| `effect_model`, `source` | Use `additive_per_allele` for a verified additive effect. Record the study-level evidence in `source`, such as a data file and methods citation. |

Supply one row per association and input allele pair. Only verified biallelic
single-nucleotide contrasts receive aligned values. After any strand correction,
an effect-allele swap negates β, reciprocates OR and reverses the interval endpoint
order. The summary includes the alignment status and evidence source. Missing or
nonmatching evidence leaves aligned values blank. Invalid or duplicate evidence
rows stop the operation.

In GCV2 format, alignment applies to the association selected for each summary
row. Use `use_gcv2_format=False` for a row per input variant and association.

```python
summary = leads.get_associations(alignment_evidence="catalog-evidence.tsv")
```

```bash
gwaslab-agent annotation get-associations --in leads.gsf \
  --alignment-evidence catalog-evidence.tsv --out associations.tsv
```

[Association operation reference](reference/analysis.md#analysisget_associations)

## Find a study's full summary statistics

Use `get_studies(accession_id=...)` to check `full_summary_stats_available` and
`full_summary_stats`. The URL in `full_summary_stats` can point to a study directory.
Use `gl.download_sumstats(accession=...)` to resolve the data file, save it locally, and
register it. The default prefers the harmonised file and falls back to the submitted file
when needed. Check the assembly in the downloaded metadata before using the data. If
discovery fails, inspect the Catalog study page or FTP index.
[Download and manage GWAS Catalog files](Download.md#download-gwas-studies-and-pgs-scoring-files) ·
[GWAS Catalog summary-statistics files](https://www.ebi.ac.uk/gwas/docs/methods/summary-statistics/)

## Plot associations by trait

This example uses rsIDs of BBJ T2D lead variants and a fixed-seed illustrative association
table in GWAS Catalog format. The diverging scale shows the direction and size of each effect.
Cell values give the individual estimates.

```python
--8<-- "examples/7_visualization/gallery_only.py:associations"
```

![Illustrative associations by trait and lead variant](images/viz/associations.png)

[Gallery figure](Gallery.md#associations) · Rebuild with
`python examples/7_visualization/render_all.py gallery_only` from the repository root.
