# Non-human GWAS

Run two workflows on published association data. Chicken egg production shows
how to keep a named sex chromosome through QC and align it with a gene track.
Arabidopsis flowering time shows how to plot a plant genome and retain the
study's hit flags.

## Run both workflows

From the repository root, install GWASLab with the plotting extra. The command
runs offline after installation using `examples/workflows/non_human_data/`.

```bash
python -m pip install -e '.[viz]'
python examples/workflows/non_human.py --out-dir ./gwaslab-non-human
```

Each output directory has a `qc.gsf` checkpoint and a `run.json` with the
study, species, assembly, input SHA-256 checksums and QC counts. Loading the
checkpoint with `gl.load(path)` restores the species and assembly from GSF.

## Chicken egg production on chromosome Z

Ding et al. (2022) measured the number of eggs laid from days 196 to 227
(EN2) in 627 hens from line W2. The workflow loads the 26 rows in Table 4
that list this trait, using `species="gallus gallus"` and `build="GRCg6a"`.
It keeps the source chromosome labels at input. After QC, the Z variants
have internal `CHR=29` and the chromosome 24 variant retains `CHR=24`.
[Study and Table 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC9361671/#Tab4)

The named interval `Z:10000000-13200000` yields 22 rows in `chicken/region.tsv`.
`chicken/leads.tsv` contains rs16131724 at 12,481,249 bp (P = 2.36 × 10⁻⁷),
selected using the study's 6.43 × 10⁻⁶ threshold and GWASLab's 500 kb lead
window. The plot shows the reported associations in this interval. The
horizontal line marks the study threshold, the triangle marks the lead and
the Ensembl 104 track includes `PRLR`. The GTF and GWAS use GRCg6a coordinates.
[Ensembl GRCg6a](https://www.ensembl.org/genome/GCA_000002315.5)

![Published EN2 associations on chicken chromosome Z above an Ensembl gene track](../images/workflows/non-human-chicken-region.png)

```python
--8<-- "examples/workflows/non_human.py:chicken"
```

## Arabidopsis flowering time across five chromosomes

The FT10 phenotype measures days to the first open flower at 10 °C.
John et al. (2022) released association results from a set of LD-pruned
markers. The workflow loads all 45,841 rows using
`species="arabidopsis thaliana"` and `build="TAIR10"`. QC retains all rows
and preserves the source P values and `GWAS_hit` flags.
[FT10 phenotype](https://arapheno.1001genomes.org/phenotype/261/) · [Study](https://doi.org/10.3389/fpls.2022.932512)

The Manhattan panel spans chromosomes 1–5. The QQ panel compares the
distribution of P values in the released marker set with a uniform null.
Every `GWAS_hit` flag is 0 in the source file. The figure omits a significance
threshold and `arabidopsis/top-variants.tsv` lists the ten smallest P values.
The first row is at chromosome 1, position 7,853,175 (P ≈ 1.32 × 10⁻⁷).
[Pinned FT10 results](https://github.com/grimmlab/phenotype_prediction/blob/c046e09fd767c99f21c8569c6cc29ff769b29d88/GWAS_results/ld_pruned_gwas_results_FT10.csv)

![Manhattan and QQ plots for the LD-pruned Arabidopsis FT10 association data](../images/workflows/non-human-arabidopsis-manhattan-qq.png)

```python
--8<-- "examples/workflows/non_human.py:arabidopsis"
```
