# Download reference data

## Downloading and file management system

| Functions                   | Options | Datatype | Description                                       |
|-----------------------------|---------|----------|---------------------------------------------------|
| `gl.check_available_ref()`  | `show_all=False`, `verbose=True` | `boolean` | list available reference datasets GWASLab can use |
| `gl.check_downloaded_ref()` |         |          | list downloaded reference dataset                 |
| `gl.download_ref(keyword)`  | `keyword`, `directory=None`, `local_filename=None`, `overwrite=False` | `string` | download the reference dataset                    |
| `gl.remove_file(keyword)`   | keyword | `string` | remove the downloaded dataset                     |
| `gl.get_path(keyword)`      | keyword, `verbose=True` | `string` | get the path to the reference dataset              |
| `gl.set_default_directory(path)` | path | `string` | set the default directory for downloaded files |
| `gl.get_default_directory()` | | | get the default directory path |
| `gl.scan_downloaded_files()` | `verbose=True` | `boolean` | scan data directory for unregistered files and match with available references |
| `gl.add_local_data(keyword, local_path, ...)` | keyword, local_path, format, description, md5sum, suggested_use, tbi, csi | | register a local file without downloading |
| `gl.remove_local_record(keyword)` | keyword | `string` | remove a local data record from configuration (does not delete the file) |

You can download the following files using GWASLab with the keywords:

!!! note "Processed 1KG / rsID / EAF / recombination files are hosted on Hugging Face: [Cloufield/gwaslab-reference](https://huggingface.co/datasets/Cloufield/gwaslab-reference). Official dbSNP, UCSC, Ensembl, RefSeq, and liftOver files stay at their original hosts."

Datasets you need to download explicitly if needed.

- **`1kg_eas_hg19`, `1kg_eas_hg19_tbi`**: Autosomes; 1KGp3v5 low-coverage EAS VCF and index (hg19) - *Processed, Hugging Face*
- **`1kg_eur_hg19`, `1kg_eur_hg19_tbi`**: Autosomes; 1KGp3v5 low-coverage EUR VCF and index (hg19) - *Processed, Hugging Face*
- **`1kg_amr_hg19`, `1kg_amr_hg19_tbi`**: Autosomes; 1KGp3v5 low-coverage AMR VCF and index (hg19) - *Processed, Hugging Face*
- **`1kg_afr_hg19`, `1kg_afr_hg19_tbi`**: Autosomes; 1KGp3v5 low-coverage AFR VCF and index (hg19) - *Processed, Hugging Face*
- **`1kg_sas_hg19`, `1kg_sas_hg19_tbi`**: Autosomes; 1KGp3v5 low-coverage SAS VCF and index (hg19) - *Processed, Hugging Face*
- **`1kg_pan_hg19`, `1kg_pan_hg19_tbi`**: Autosomes; 1KGp3v5 low-coverage PAN VCF and index (hg19); all ancestries - *Processed, Hugging Face*
- **`1kg_eas_hg38`, `1kg_eas_hg38_tbi`**: Autosomes; 1KGp3v5 30x EAS VCF and index (hg38) - *Processed, Hugging Face*
- **`1kg_eur_hg38`, `1kg_eur_hg38_tbi`**: Autosomes; 1KGp3v5 30x EUR VCF and index (hg38) - *Processed, Hugging Face*
- **`1kg_afr_hg38`, `1kg_afr_hg38_tbi`**: Autosomes; 1KGp3v5 30x AFR VCF and index (hg38) - *Processed, Hugging Face*
- **`1kg_amr_hg38`, `1kg_amr_hg38_tbi`**: Autosomes; 1KGp3v5 30x AMR VCF and index (hg38) - *Processed, Hugging Face*
- **`1kg_sas_hg38`, `1kg_sas_hg38_tbi`**: Autosomes; 1KGp3v5 30x SAS VCF and index (hg38) - *Processed, Hugging Face*
- **`1kg_pan_hg38`, `1kg_pan_hg38_tbi`**: Autosomes; 1KGp3v5 30x PAN VCF and index (hg38); all ancestries - *Processed, Hugging Face*
- **`dbsnp_v151_hg19`**: dbSNP v151 (hg19, !!very large) - *Original source*
- **`dbsnp_v151_hg38`**: dbSNP v151 (hg38, !!very large) - *Original source*
- **`dbsnp_v157_hg19`**: dbSNP v157 (hg19, !!very large) - *Original source*
- **`dbsnp_v157_hg38`**: dbSNP v157 (hg38, !!very large) - *Original source*
- **`ucsc_genome_hg19`**: UCSC human reference genome (hg19) - *Original source*
- **`ucsc_genome_hg38`**: UCSC human reference genome (hg38) - *Original source*
- **`1kg_dbsnp151_hg19_auto`**: Autosomes; 1KGp3v5 variants SNPID-rsID conversion table (hg19) - *Processed, Hugging Face*
- **`1kg_dbsnp151_hg38_auto`**: Autosomes; 1KGp3v5 variants SNPID-rsID conversion table (hg38) - *Processed, Hugging Face*
- **`1kg_hm3_hg19_eaf`**: 1KG HapMap3 hg19 EAF (GRCh37) provides allele frequency estimates for the HapMap3 populations on the hg19 reference genome, derived from 1000 Genomes Project data - *Processed, Hugging Face*
- **`1kg_hm3_hg38_eaf`**: 1KG HapMap3 hg38 EAF (GRCh38) provides allele frequency estimates for the HapMap3 populations on the hg38 reference genome, derived from 1000 Genomes Project data - *Processed, Hugging Face*

!!! note "tbi index file will be automatically downloaded when you download VCF files"

!!! example "Download and check the local path of `1kg_eas_hg19`"
    ```python
    gl.download_ref("1kg_eas_hg19")

    gl.get_path("1kg_eas_hg19")
    '/Users/user/work/gwaslab/src/gwaslab/data/EAS.ALL.split_norm_af.1kgp3v5.hg19.vcf.gz'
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

Downloaded **files** go under `~/.gwaslab/` (`data_directory`). The local **registry** (`config.json`, mapping keywords → paths) also defaults to `~/.gwaslab/config.json`. On first import, GWASLab migrates a legacy registry from `{package}/data/config.json` if present.

| Key | Default | Override |
|-----|---------|----------|
| `data_directory` | `~/.gwaslab/` | `gl.set_default_directory()`, `gwaslab init --directory DIR`, `gwaslab config set data_directory PATH`, or `GWASLAB_DATA_DIR` |
| `config` | `~/.gwaslab/config.json` | `gl.options.set_option("config", path)`, `gwaslab config set config PATH`, or `GWASLAB_CONFIG` |
| `reference` | package `data/reference.json` | `gl.update_available_ref()` to refresh from GitHub |

User overrides for `data_directory` and `config` are persisted in `~/.gwaslab/settings.json`.

!!! example
    ```python
    gl.set_default_directory("/data/refs/")
    gl.options.paths["config"]  # ~/.gwaslab/config.json by default
    gl.get_path("1kg_eas_hg19")  # resolves from registry; does not download
    ```

CLI:

```bash
gwaslab init                          # create dirs, migrate config, scan default data_directory
gwaslab init --directory /data/refs   # set data_directory (persisted) and scan
gwaslab config set data_directory /data/refs
gwaslab path config                   # show registry JSON path
```

### Storage layout

| Location | Purpose |
|----------|---------|
| `~/.gwaslab/` (`data_directory`) | Downloaded genomic refs, sumstats subdirs (`GCST…/`), recombination extracts |
| `~/.gwaslab/config.json` | Registry: keyword → `{local_path, kind, source, …}` |
| `~/.gwaslab/settings.json` | Persisted path overrides |
| `~/.gwaslab/lookup/` | Harmonize rsID sweep cache (per workflow) |
| `~/.gwaslab/recombination/hg19/`, `hg38/` | Lazy-downloaded recombination maps |
| Package `data/` | Read-only catalog (`reference.json`), built-in HapMap3/chains |
| `platformdirs` user cache (`gwaspipe`) | infer_strand HDF5 cache (outside `data_directory`) |

Registry entries include **`kind`**: `ref` (catalog/local genomic refs) or `sumstats` (GWAS Catalog GCST). Filter with `gwaslab list ref --downloaded --kind ref`.

`gl.check_downloaded_ref()` lists the registered files, `gl.remove_file(keyword)` deletes
one (or delete it from `data_directory`), and `gl.update_available_ref()` refreshes the
catalog of keywords from GitHub. `gl.get_path(keyword)` returns `False` for a keyword that
has not been downloaded.

!!! note "Format dictionary"
    `gl.options.set_option("formatbook", "/path/formatbook.json")` replaces the format
    dictionary used to [read](guides/load-save/load.md#pick-the-format-by-software-name) and [write](guides/load-save/save.md#pick-the-target-format) summary statistics.
