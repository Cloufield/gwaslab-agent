# Non-human GWAS inputs

The files support the offline `non_human.py` workflow.

| Bundled file | Upstream source and extraction | Data terms |
| --- | --- | --- |
| `chicken-en2.tsv` | From Ding et al. (2022), Table 4. Keep the 26 rows whose comma-separated trait list includes EN2. Copy rsID, chromosome, position and P value, removing position thousands separators. Preserve `Z` and the table's GRCg6a coordinates. [Table 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC9361671/#Tab4) · [Article](https://doi.org/10.1186/s40104-022-00744-w) | The article's data waiver is [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/). |
| `chicken-GRCg6a-ensembl104-Z.gtf` | From the Ensembl release 104 GTF. Keep the metadata headers and `gene` records with seqname `Z`, start ≤ 13,200,000 and end ≥ 10,000,000. Keep the original coordinates and attributes. [Release 104 GTF](https://ftp.ensembl.org/pub/release-104/gtf/gallus_gallus/Gallus_gallus.GRCg6a.104.gtf.gz) | [Ensembl data terms](https://www.ensembl.org/about/articles/ensembl-content-disclaimer). |
| `arabidopsis-ft10.csv.gz` | Gzip the unchanged CSV from John et al. (2022) with a zero modification time. The authors' file is already LD-pruned and contains 45,841 rows, including `GWAS_hit`. [Pinned CSV](https://raw.githubusercontent.com/grimmlab/phenotype_prediction/c046e09fd767c99f21c8569c6cc29ff769b29d88/GWAS_results/ld_pruned_gwas_results_FT10.csv) · [Article](https://doi.org/10.3389/fpls.2022.932512) | The upstream repository uses the MIT license. Its notice is included in [FT10-LICENSE](FT10-LICENSE). |

The SHA-256 of the decompressed FT10 CSV is
`87e3b7baf77cf801eed92fa9f66fde35bee51eadfecc19ed1386383e513803b9`.
The SHA-256 of the upstream compressed Ensembl GTF is
`4696e2cac4f01a64abdfb786b236001a1b0cc9860b4f99665c2a936dae0186a3`.
The workflow writes the checksums of the bundled files it used into its run
reports.
