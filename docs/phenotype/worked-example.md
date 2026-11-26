# From repeated blood pressure measurements to a GWAS phenotype

This example follows **504 individuals through 1,229 visits**. Five independently
ordered tables contain the sample roster, enrollment, genetic PCs, blood
pressure measurements and medication records. We assemble them by ID, compare
three ways of defining blood pressure, then export the mean adjusted systolic
blood pressure (SBP) for **480 individuals**.

The sample IDs, population labels and projected genetic PC1/PC2 come from the
1000 Genomes East Asian panel in GWASTutorial. The roster includes 93 CDX,
103 CHB, 105 CHS, 104 JPT and 99 KHV participants. Age, dates, blood pressure
and treatment are simulated with seed `20261124`. All clinical values in this
example are synthetic. [Tutorial dataset](https://github.com/Cloufield/GWASTutorial/tree/aac2793ef066ebc3669f54bff2d043e92e11bd02/01_Dataset) · [Source of projected genetic PCs](https://cloufield.github.io/GWASTutorial/assets/plots/05_pca/pc1_pc2_eas.html)

## Run the example

[Download the example ZIP](example/longitudinal.zip). Extract it, open the
directory containing `study.yaml`, and run these commands with GWASLab v5
and the `viz` extra installed.

```bash
gwaslab-agent phenotype assemble --config study.yaml --out assembled
python analyze.py --config study.yaml --out results
```

Individual downloads are also available. The assembler resolves source paths
relative to [study.yaml](example/longitudinal/study.yaml). The [analysis script](example/longitudinal/analyze.py) runs the three definitions, GWAS export and plots.

| Input table | Unit of observation | Columns used |
| --- | --- | --- |
| [Roster](example/longitudinal/roster.tsv) | Person | FID and IID, the master sample keys |
| [Enrollment](example/longitudinal/enrollment.tsv) | Person | Population, age at entry, enrollment date, optional event date and censoring date |
| [Genetic PCs](example/longitudinal/ancestry.tsv) | Person with projected coordinates | FID, IID, PC1 and PC2 |
| [Measurements](example/longitudinal/measurements.tsv) | Visit | IID, visit ID, visit date, SBP and diastolic blood pressure (DBP) |
| [Medication](example/longitudinal/medication.tsv) | Visit with a treatment record | IID, visit ID and treatment status |

To regenerate the five inputs, run `python simulate.py /path/to/GWASTutorial --out .`
using the tutorial revision linked above. The script joins the published PC
coordinates to their sample IDs and verifies their population labels.
[Simulation script](example/longitudinal/simulate.py)

## Check what matched

`assembled/participants.tsv` has one row per roster member. `assembled/visits.tsv`
has one row per measured visit and keeps its date, original measurements,
treatment status and adjusted measurements. Enrollment and event dates stay
in the participant table for later time-to-event analyses.

| Source in matches.tsv | Source rows | Matched source rows | Target rows without a source record |
| --- | ---: | ---: | ---: |
| Roster | 504 | 504 | 0 |
| Enrollment | 504 | 504 | 0 |
| Genetic PCs | 500 | 500 | 4 people |
| Measurements | 1,229 | 1,229 | 0 |
| Medication | 1,149 | 1,149 | 80 visits |

The 80 visits without a medication row and 28 visits explicitly coded
`unknown` both have missing adjusted measurements. A recorded `no` keeps the
measured value. `N_UNMATCHED` counts unused **source** rows, including IDs
outside the roster. `N_WITHOUT_SOURCE` counts **target** rows without a match.
For this example all source rows match.

## Inspect one person's visits

At each treated visit the example adds 15 mmHg to SBP and 10 mmHg to DBP.
These are the offsets used to simulate treatment in this dataset. In
`visits.tsv`, sample `HG00556` changes treatment status between V1 and V2.
[Medication adjustment methods](adjustment.md)

| Visit | Date | BP medication | Observed SBP | Adjusted SBP | Observed DBP | Adjusted DBP |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| V0 | 2014-01-27 | no | 117.3 | 117.3 | 80.3 | 80.3 |
| V1 | 2014-12-08 | no | 125.9 | 125.9 | 76.7 | 76.7 |
| V2 | 2015-10-04 | yes | 106.5 | 121.5 | 72.2 | 82.2 |

## Choose one phenotype per person

All three definitions retain 504 rows. Their counts differ because each rule
uses different observations. A missing baseline remains missing even when that
person has later visits.

| Definition | SBP available | DBP available | Both available | Adjusted SBP for HG00556 |
| --- | ---: | ---: | ---: | ---: |
| Baseline (V0) | 418 | 417 | 400 | 117.3 |
| Latest visit with both adjusted values | 476 | 476 | 476 | 121.5 |
| Mean over valid visits per trait | 484 | 483 | 476 | 121.57 |

`baseline.tsv` and `latest.tsv` record the selected visit and date. For ties at
the latest eligible date, the greatest configured `tie_break` wins. Supply a
numeric collection order when that is the intended ordering. For this dataset
the ordered identifiers are V0 through V4. `mean.tsv` records the contributing
visit count and first and last dates **per trait**. A count of zero gives a
missing mean. `definitions.tsv` records each rule and its completeness fields.

```python
import gwaslab_agent as gl

study = gl.PhenotypeStudy.from_config("study.yaml")
mean = study.to_phenotype(rule="mean", fields=["SBP_adj", "DBP_adj"])
latest = study.to_phenotype(**study.derivations["latest"])
print(study.visits.loc[study.visits.IID.eq("HG00556")])
print(mean.qc())
```

To assemble DataFrames directly, pass the same declarations to
`gl.PhenotypeStudy.from_tables(...)` and put a DataFrame in each `source`.
For example, with the inputs supplied here:

```python
from pathlib import Path
import yaml
import pandas as pd

config = Path("study.yaml")
spec = yaml.safe_load(config.read_text())
sources = [spec["roster"], spec["measurements"],
           *spec["participant_tables"].values(), *spec["visit_tables"].values()]
for source in sources:
    source["source"] = pd.read_csv(config.parent / source["source"], sep="\t",
                                   dtype="string", keep_default_na=False)
study = gl.PhenotypeStudy.from_tables(**spec)
```

The YAML maps input names such as `sample` and `visit_id` to canonical `IID`
and `VISIT`. Declare individual or visit traits, covariates, ISO dates and
field-specific missing codes in their source. FID and IID are used together
when both sides supply them. An IID-only join requires unambiguous individuals.
Each source must have a unique key at its declared level.

## Export and visualize the GWAS sample

```python
covars = ["age", "PC1", "PC2"]
sample = mean.select_samples(trait="SBP_adj", covariates=covars)
sample.export_gwas("results/gwas", trait="SBP_adj", covariates=covars,
                   include_history=True)
```

Of 484 people with a mean adjusted SBP, 480 also have age and both genetic PCs.
The exported phenotype is in mmHg. `phenotype.tsv`, `covariates.tsv` and
`keep.tsv` contain the same 480 ordered sample keys. For a residual phenotype,
use `sample.residualize("SBP_adj", covariates=covars, out="SBP_resid")`;
the returned object also supports z-score and inverse-normal transformations.

The genetic PC plot uses the tutorial's projected coordinates for **500** roster
members and **480** GWAS participants. The colors identify the same five
populations in all three figures.

![Projected genetic PC1 and PC2 by population for the roster and final GWAS sample](example/ancestry.png)

```python
--8<-- "docs/phenotype/example/longitudinal/analyze.py:ancestry"
```

The phenotype PC plot uses **476** people with both mean adjusted SBP and DBP.
Each axis reports its share of the total variance across the two standardized
traits. PC1 explains **82.63%** and PC2 explains **17.37%**.

![PC scores calculated from adjusted SBP and DBP, colored by population](example/blood_pressure_pcs.png)

```python
--8<-- "docs/phenotype/example/longitudinal/analyze.py:pcs"
```

The age distributions use the **480** participants in the GWAS export.

![Enrollment age by population for the final GWAS sample](example/age.png)

```python
--8<-- "docs/phenotype/example/longitudinal/analyze.py:age"
```

## Assemble tables with one row per individual

Use the roster to define the cohort, then declare the fields to import from
each table. An individual missing from a source retains a row with missing
values for those fields. The result supports the same methods as a single-table
`Phenotype`. The enrollment and PC tables from this example can also be assembled on their own.

```python
import gwaslab_agent as gl

cross_sectional = gl.PhenotypeStudy.from_tables(
    roster={"source": "roster.tsv"},
    participant_tables={
        "enrollment": {"source": "enrollment.tsv", "rename": {"sample": "IID"},
                       "covariates": {"age": "quantitative", "population": "categorical"}},
        "genetics": {"source": "ancestry.tsv", "covariates": {"PC1": "quantitative", "PC2": "quantitative"}},
    },
)
people = cross_sectional.to_phenotype()
print(cross_sectional.report)
```
