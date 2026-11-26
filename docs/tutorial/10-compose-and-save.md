# 10. Compose and save

Use the harmonized T2D data from [chapter 3](03-harmonize.md) and the ABF table
from [chapter 7](07-finemap.md). Run this chapter from the repository root:

```bash
python examples/tutorial/render_all.py ch10_export
```

## Compose a vector figure

The regional association track, PIP track and gene track share the same
GRCh37 coordinate axis. The SVG keeps the markers vector and the text
editable. Set `scatter.rasterized` to `False` for this small region.

The gene track uses an Ensembl GRCh37 release 87 subset for the PAX4 window.
[Reference data citations](../PaperReference.md#reference-data-and-regions) ·
[Data terms](../LICENSE.md#data-and-reference-terms)

```python
--8<-- "examples/tutorial/ch10_export.py:figure"
```

![PAX4 association, PIP and gene panels](../images/tutorial/pax4_figure.png)

[Download the vector figure](../images/tutorial/pax4_figure.svg).

## Export SSF and GSF

Save the genome-wide QC result as [GWAS-SSF](../PaperReference.md#methods-and-tools)
for exchange with other tools. Save the locus as GSF to keep the table, metadata
and the steps that produced it.
The example starts from the original text file.

```python
--8<-- "examples/tutorial/ch10_export.py:save"
```

## Replay from the original file

Run the CLI in `examples/tutorial/output/` or in the directory set by
`GWASLAB_AGENT_TUTORIAL_WORK`. The pipeline applies the recorded QC and region filter
to the original file.

```bash
gwaslab-agent io history --in pax4.gsf --as-pipeline steps.yaml
gwaslab-agent run steps.yaml --in bbj_t2d.txt.gz --out-dir replay/
```

`replay/run.json` records the status and steps. The CLI result includes a
checksum of the replayed table. The example checks it against `pax4.gsf`.
See the [pipeline reference](../CLI.md#pipelines) for checkpoints and resume.
