# Download and manage data

[Reference data citations](PaperReference.md#reference-data-and-regions) ·
[Data and reference terms](LICENSE.md#data-and-reference-terms)

## Download GWAS studies and PGS scoring files

Install the network extra with `pip install "gwaslab-agent[ref]"`. Start with a `GCST…` study
accession for full GWAS Catalog summary statistics or a `PGS…` score accession for a PGS
Catalog scoring file. Full summary statistics are available only for studies that provide them.

### Choose a file version

| Dataset | Default | To request a specific version |
|---|---|---|
| GWAS Catalog summary statistics | Prefer the harmonised file, then fall back to the submitted file | Use `harmonised=False` in Python or `--no-harmonised` in the CLI for the submitted file only |
| PGS Catalog scoring file | Original scoring file | Use `build="GRCh37"` or `build="GRCh38"` in Python, or `--build GRCh37` or `--build GRCh38` in the CLI. An unavailable requested build produces an error |

The `build` argument in a mixed batch applies to PGS files. Check the GWAS file's metadata
for its assembly before combining it with other datasets. GWASLab saves available GWAS YAML
metadata and checksums and verifies checksums that match the selected file. It also verifies
the PGS file's gzip integrity, accession, and requested version.

### Download one file or a batch

=== "Python"

    ```python
    import gwaslab_agent as gl

    sumstats_path = gl.download_sumstats("GCST90002446")
    score_path = gl.download_pgs("PGS000001", build="GRCh38")
    results = gl.download_datasets(
        ["GCST90002446", "PGS000001"], build="GRCh38", output_dir="./catalog-data"
    )
    for item in results:
        if item["status"] == "ok":
            print(item["key"], item["path"])
        else:
            print(item["accession"], item["error"]["message"])
    ```

=== "CLI"

    ```bash
    gwaslab-agent reference download-sumstats --accession GCST90002446
    gwaslab-agent reference download-pgs --accession PGS000001 --build GRCh38
    gwaslab-agent reference download-datasets --accessions GCST90002446 PGS000001 \
      --build GRCh38 --output-dir ./catalog-data
    ```

Single downloads return the absolute path. Pass a GWAS file to [`gl.load()`](guides/load-save/load.md)
using the format and assembly given by the study. Pass the PGS file to
[`io.read_score()` or `gl.score_pgs()`](GenomicIO.md#read-and-apply-a-pgs-catalog-score).

A batch continues after individual failures and returns one result per accession, in input
order. Each result contains `accession` and `status`, plus `path` and `key` on success or
an `error` with a type and message on failure. The CLI includes the complete list in the
JSON `value` field and exits with code `5` if any item failed.

GWASLab stores files in an accession subdirectory such as `./catalog-data/PGS000001/`
and automatically registers them in the active `config.json`. `output_dir` or `--output-dir`
sets the base directory for the files. Downloads reuse matching registered files by default.
Use `overwrite=True` or `--overwrite` to fetch a fresh copy. On an HTTPS connection failure
to the EMBL-EBI file server, GWASLab retries over HTTP and records the protocol used.

### Find, import or remove local datasets

```bash
gwaslab-agent list refs --kind sumstats
gwaslab-agent list refs --kind pgs --source pgs_catalog
gwaslab-agent reference get-path --name GCST90002446:harmonised
gwaslab-agent reference get-path --name PGS000001:GRCh38
gwaslab-agent reference scan-downloaded-files --directory ./catalog-data --recursive
gwaslab-agent reference remove-local-record --keyword PGS000001:GRCh38
```

The Python equivalents are `gl.check_downloaded_ref(kind="pgs", source="pgs_catalog")`,
`gl.get_path("PGS000001:GRCh38")`, `gl.scan_downloaded_files(directory="./catalog-data", recursive=True)`,
and `gl.remove_local_record("PGS000001:GRCh38")`.

| Registry key | File selected |
|---|---|
| `GCST90002446:raw` | Submitted GWAS summary statistics |
| `GCST90002446:harmonised` | Harmonised GWAS summary statistics |
| `GCST90002446` | Harmonised file if registered and present, otherwise the submitted file if present |
| `PGS000001` | Original scoring file |
| `PGS000001:GRCh37` or `PGS000001:GRCh38` | Scoring file with harmonized positions for that assembly |

The scan imports recognizable Catalog files from disk without network access. Use `--recursive`
to find files in accession subdirectories. Removal keeps the file on disk by default.
Pass `--delete-file` or `delete_file=True` to also delete the data and its unshared registered sidecars.

!!! tip "Confirm the exact version before analysis"
    Use the registry key returned by a batch to distinguish harmonised GWAS data from a
    submitted file used as a fallback. Use a version-specific key in `get_path` when an
    analysis requires that exact file. A missing version returns `False` in Python.

### Copyable prompt for Codex

```text
Use GWASLab v5 to download GWAS Catalog study GCST90002446 and the PGS Catalog score
PGS000001 into ./catalog-data. Prefer the harmonised GWAS file and use the GRCh38 PGS
file. Reuse matching files from the local registry. For each accession, report the
registry key, absolute path, actual file version, and assembly when recorded. If one
download fails, continue with the others and give the accession and error message.
```

[Download and registry API reference](reference/reference.md)

## Downloading and file management system

| Functions                   | Options | Datatype | Description                                       |
|-----------------------------|---------|----------|---------------------------------------------------|
| `gl.check_available_ref()`  | `show_all=False`, `verbose=True` | `dict` | List available reference datasets |
| `gl.check_downloaded_ref()` | `kind=None`, `source=None` | `dict` | List registered local datasets with optional filters |
| `gl.download_ref(name)`     | `directory=None`, `local_filename=None`, `overwrite=False` | `str` or `None` | Download a reference dataset by name |
| `gl.remove_file(name)`      | `name` | `None` | Delete a registered file and remove its record |
| `gl.get_path(name)`         | `raise_on_missing=False` | `str` or `False` | Look up a local dataset by registry key |
| `gl.set_default_directory(path)` | path | `string` | set the default directory for downloaded files |
| `gl.get_default_directory()` | | | get the default directory path |
| `gl.scan_downloaded_files()` | `directory=None`, `recursive=False` | `bool` | Import recognizable local files into the registry |
| `gl.add_local_data(keyword, local_path, ...)` | `format`, `description`, `md5sum`, `suggested_use`, `tbi`, `csi` | `bool` | Register a local reference file |
| `gl.remove_local_record(keyword)` | `delete_file=False` | `bool` | Remove a registry record and optionally delete the corresponding file |

You can download the following files using GWASLab with the keywords:

!!! note "Processed 1KG / rsID / EAF / recombination files are hosted on Hugging Face: [Cloufield/gwaslab-reference](https://huggingface.co/datasets/Cloufield/gwaslab-reference). Official dbSNP, UCSC, Ensembl, RefSeq, and liftOver files stay at their original hosts."

Datasets you need to download explicitly if needed.

- **`1kg_eas_hg19`**: Autosomes; 1KGp3v5 low-coverage EAS VCF; its `.tbi` index is downloaded with it (hg19) - *Processed, Hugging Face*
- **`1kg_eur_hg19`**: Autosomes; 1KGp3v5 low-coverage EUR VCF; its `.tbi` index is downloaded with it (hg19) - *Processed, Hugging Face*
- **`1kg_amr_hg19`**: Autosomes; 1KGp3v5 low-coverage AMR VCF; its `.tbi` index is downloaded with it (hg19) - *Processed, Hugging Face*
- **`1kg_afr_hg19`**: Autosomes; 1KGp3v5 low-coverage AFR VCF; its `.tbi` index is downloaded with it (hg19) - *Processed, Hugging Face*
- **`1kg_sas_hg19`**: Autosomes; 1KGp3v5 low-coverage SAS VCF; its `.tbi` index is downloaded with it (hg19) - *Processed, Hugging Face*
- **`1kg_pan_hg19`**: Autosomes; 1KGp3v5 low-coverage PAN VCF; its `.tbi` index is downloaded with it (hg19); all ancestries - *Processed, Hugging Face*
- **`1kg_eas_hg38`**: Autosomes; 1KGp3v5 30x EAS VCF; its `.tbi` index is downloaded with it (hg38) - *Processed, Hugging Face*
- **`1kg_eur_hg38`**: Autosomes; 1KGp3v5 30x EUR VCF; its `.tbi` index is downloaded with it (hg38) - *Processed, Hugging Face*
- **`1kg_afr_hg38`**: Autosomes; 1KGp3v5 30x AFR VCF; its `.tbi` index is downloaded with it (hg38) - *Processed, Hugging Face*
- **`1kg_amr_hg38`**: Autosomes; 1KGp3v5 30x AMR VCF; its `.tbi` index is downloaded with it (hg38) - *Processed, Hugging Face*
- **`1kg_sas_hg38`**: Autosomes; 1KGp3v5 30x SAS VCF; its `.tbi` index is downloaded with it (hg38) - *Processed, Hugging Face*
- **`1kg_pan_hg38`**: Autosomes; 1KGp3v5 30x PAN VCF; its `.tbi` index is downloaded with it (hg38); all ancestries - *Processed, Hugging Face*
- **`dbsnp_v151_hg19`**: dbSNP v151 (hg19, !!very large); saved as `00-All.b151.hg19.vcf.gz` - *Original source*
- **`dbsnp_v151_hg38`**: dbSNP v151 (hg38, !!very large); saved as `00-All.b151.hg38.vcf.gz` (both builds are `00-All.vcf.gz` upstream) - *Original source*
- **`dbsnp_v157_hg19`**: dbSNP v157 (hg19, !!very large) - *Original source*
- **`dbsnp_v157_hg38`**: dbSNP v157 (hg38, !!very large) - *Original source*
- **`ucsc_genome_hg19`**: UCSC human reference genome (hg19) - *Original source*
- **`ucsc_genome_hg38`**: UCSC human reference genome (hg38) - *Original source*
- **`19to38`**, **`38to19`**: UCSC liftOver chain files - *Original source*
- **`19to38_bridge`**: UCSC hg19→hg38 chainBridge file (fills gaps of `19to38`) - *Original source*
- **`testlink`**: small chr22 EAS VCF used by tests and examples - *Processed*
- **`1kg_dbsnp151_hg19_auto`**: Autosomes; 1KGp3v5 variants SNPID-rsID conversion table (hg19) - *Processed, Hugging Face*
- **`1kg_dbsnp151_hg38_auto`**: Autosomes; 1KGp3v5 variants SNPID-rsID conversion table (hg38) - *Processed, Hugging Face*
- **`1kg_hm3_hg19_eaf`**: 1KG HapMap3 hg19 EAF (GRCh37) provides allele frequency estimates for the HapMap3 populations on the hg19 reference genome, derived from 1000 Genomes Project data - *Processed, Hugging Face*
- **`1kg_hm3_hg38_eaf`**: 1KG HapMap3 hg38 EAF (GRCh38) provides allele frequency estimates for the HapMap3 populations on the hg38 reference genome, derived from 1000 Genomes Project data - *Processed, Hugging Face*

!!! note "The `.tbi` index is downloaded together with every VCF that has one in the catalog (including dbSNP `GCF_*.gz`). A file that fails its MD5 check is moved to `<file>.md5_failed` and is not registered, so the next call downloads it again."

!!! example "Download and check the local path of `1kg_eas_hg19`"
    ```python
    gl.download_ref("1kg_eas_hg19")

    gl.get_path("1kg_eas_hg19")
    '/path/to/gwaslab/src/gwaslab_agent/data/EAS.ALL.split_norm_af.1kgp3v5.hg19.vcf.gz'
    ```

!!! example "Download to a custom directory"
    ```python
    gl.set_default_directory("/path/to/custom/directory")
    gl.download_ref("1kg_eas_hg19")
    ```

!!! example "Register a local file"
    ```python
    gl.add_local_data(
        keyword="my_custom_ref",
        local_path="/path/to/my/file.vcf.gz",
        format="vcf",
        description="My custom reference file",
        suggested_use="Harmonization"
    )
    ```

Other reference datasets GWASLab uses to create regional plot and annotate variants (GWASLab will automatically download and process these files when needed): 

| Keyword              | Description                                                   | Note               |
|----------------------|---------------------------------------------------------------|--------------------|
| `recombination_hg19` | Recombination rate reference files from Hapmap Project (hg19) | Processed, Hugging Face |
| `recombination_hg38` | Recombination rate reference files from Hapmap Project (hg38) | Processed, Hugging Face |
| `ensembl_hg19_gtf`   | GTF file for genes from Ensembl (hg19)                        | Original source    |
| `ensembl_hg38_gtf`   | GTF file for genes from Ensembl (hg38)                        | Original source    |
| `refseq_hg19_gtf`    | GTF file for genes from Refseq (hg19)                         | Original source    |
| `refseq_hg38_gtf`    | GTF file for genes from Refseq (hg38)                         | Original source    |


## Configuration and paths

Downloaded **files** go under `~/.gwaslab_agent/` (`data_directory`). The local **registry** (`config.json`, mapping keywords → paths) also defaults to `~/.gwaslab_agent/config.json`. On first import, GWASLab migrates a legacy registry from `{package}/data/config.json` if present.

GWASLab 4.x keeps its files in `~/.gwaslab/`, which v5 does not read. Register those files
in the v5 registry with `gwaslab-agent reference scan-downloaded-files --directory ~/.gwaslab`;
they stay where they are. See [Coming from GWASLab 4.x](get-started/install.md#coming-from-gwaslab-4x).

| Key | Default | Override |
|-----|---------|----------|
| `data_directory` | `~/.gwaslab_agent/` | `gl.set_default_directory()`, `gwaslab-agent config set-default-directory --dir-path DIR`, or `GWASLAB_AGENT_DATA_DIR` |
| `config` | `config.json` under the startup data directory | `gl.options.set_option("config", path)` or `GWASLAB_AGENT_CONFIG` |
| `reference` | package `data/reference.json` | `gl.update_available_ref()` to refresh from GitHub |

`set-default-directory` persists the data directory in `~/.gwaslab_agent/settings.json`.
Use `persist=True` with `gl.options.set_option("config", path)` to persist a registry path.
For an isolated CLI workflow, set both `GWASLAB_AGENT_DATA_DIR` and `GWASLAB_AGENT_CONFIG` before running GWASLab.

!!! example
    ```python
    gl.set_default_directory("/data/refs/")
    gl.options.paths["config"]  # ~/.gwaslab_agent/config.json by default
    gl.get_path("1kg_eas_hg19")  # resolves from registry; does not download
    ```

```bash
gwaslab-agent config get-default-directory
gwaslab-agent config set-default-directory --dir-path /data/refs
gwaslab-agent reference scan-downloaded-files --recursive
```

### Storage layout

| Location | Purpose |
|----------|---------|
| `~/.gwaslab_agent/` (`data_directory`) | Downloaded genomic refs, Catalog subdirs (`GCST…/` and `PGS…/`), recombination extracts |
| `~/.gwaslab_agent/config.json` | Registry: keyword → `{local_path, kind, source, …}` |
| `~/.gwaslab_agent/settings.json` | Persisted path overrides |
| `~/.gwaslab_agent/lookup/` | Harmonize rsID sweep cache (per workflow) |
| `~/.gwaslab_agent/recombination/hg19/`, `hg38/` | Lazy-downloaded recombination maps |
| Package `data/` | Read-only catalog (`reference.json`), built-in HapMap3 lists; UCSC chains only in a repository checkout |
| `platformdirs` user cache (`gwaspipe`) | infer_strand HDF5 cache (outside `data_directory`) |

Registry entries have a `kind` of `ref`, `sumstats`, or `pgs`. Filter them with
`gl.check_downloaded_ref(kind="pgs")` or `gwaslab-agent list refs --kind pgs`.

`gl.check_downloaded_ref()` lists the registered files, `gl.remove_file(keyword)` deletes
one (or delete it from `data_directory`), and `gl.update_available_ref()` refreshes the
catalog of keywords from GitHub. `gl.get_path(keyword)` returns `False` for a keyword that
has not been downloaded.

!!! note "Format dictionary"
    `gl.options.set_option("formatbook", "/path/formatbook.json")` replaces the format
    dictionary used to [read](guides/load-save/load.md#pick-the-format-by-software-name) and [write](guides/load-save/save.md#pick-the-target-format) summary statistics.
