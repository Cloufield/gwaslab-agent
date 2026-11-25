"""Generate the inputs for the simulated blood-pressure workflow."""

from textwrap import fill

import numpy as np
import pandas as pd
import yaml

SEED = 20261124
BUILD = "38"
REGION = "1:45001-55001"
WINDOW_KB = 5
COVARIATES = ["age", "PC1"]
COHORT_SIZES = {"discovery_a": 800, "discovery_b": 850, "outcome": 1000, "target": 500}
CAUSAL_EFFECTS = [.52, -.45, .42, .38, -.42, .41, -.40, .43]


def write_inputs(directory):
    rng = np.random.default_rng(SEED)
    rows = []
    for chrom in range(1, 23):
        positions = [10_001, 20_001, 75_001, 85_001]
        if chrom <= len(CAUSAL_EFFECTS):
            positions.extend(range(50_001, 53_001, 250))
        for i, pos in enumerate(sorted(positions)):
            ref, alt = [("A", "G"), ("C", "T"), ("G", "A"), ("T", "C")][i % 4]
            rows.append((f"{chrom}:{pos}:{ref}:{alt}", chrom, pos, ref, alt))
    variants = pd.DataFrame(rows, columns=["SNPID", "CHR", "POS", "NEA", "EA"])
    write_reference(directory, variants)

    frequencies = rng.uniform(.2, .45, len(variants))
    for name, size in COHORT_SIZES.items():
        cohort = directory / name
        cohort.mkdir(exist_ok=True)
        ids = [f"{name}-{i:04d}" for i in range(size)]
        dosage = simulate_genotypes(rng, variants, size, frequencies)
        write_vcf(cohort / "genotypes.vcf", variants, ids, dosage)
        write_phenotypes(cohort, rng, variants, ids, dosage)


def write_reference(directory, variants):
    with (directory / "reference.fa").open("w", encoding="utf-8") as fasta:
        for chrom, block in variants.groupby("CHR"):
            sequence = list("A" * 90_000)
            for row in block.itertuples(index=False):
                sequence[row.POS - 1] = row.NEA
            fasta.write(f">{chrom}\n{fill(''.join(sequence), width=70)}\n")

    with (directory / "genes.gtf").open("w", encoding="utf-8") as gtf:
        for chrom in range(1, len(CAUSAL_EFFECTS) + 1):
            name = f"SIMBP{chrom}"
            attrs = f'gene_id "{name}"; gene_name "{name}"; gene_biotype "protein_coding";'
            for feature, start, end in [("gene", 48_000, 53_500), ("exon", 49_500, 50_600),
                                        ("exon", 52_400, 53_100)]:
                gtf.write(f"{chrom}\tsimulation\t{feature}\t{start}\t{end}\t.\t+\t.\t{attrs}\n")
    known = variants.loc[variants.CHR.isin([1, 2, 3]) & variants.POS.eq(50_001), ["CHR", "POS", "SNPID"]]
    known.to_csv(directory / "known-loci.tsv", sep="\t", index=False)


def simulate_genotypes(rng, variants, size, frequencies):
    haplotypes = rng.binomial(1, frequencies, size=(size, 2, len(variants)))
    for _, block in variants.loc[variants.POS.between(50_001, 53_000)].groupby("CHR"):
        anchor, *tags = block.index
        for i, tag in enumerate(tags):
            inherited = haplotypes[:, :, anchor]
            if i % 3 == 0:
                inherited = 1 - inherited
            haplotypes[:, :, tag] = np.where(rng.random((size, 2)) < .78, inherited, haplotypes[:, :, tag])
    return haplotypes.sum(axis=1)


def write_vcf(path, variants, ids, dosage):
    gt = np.array(["0/0", "0/1", "1/1"])
    with path.open("w", encoding="utf-8") as vcf:
        vcf.write("##fileformat=VCFv4.2\n##reference=GRCh38\n")
        for chrom in range(1, 23):
            vcf.write(f"##contig=<ID={chrom},length=90000>\n")
        vcf.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        vcf.write("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *ids]) + "\n")
        for row, genotypes in zip(variants.itertuples(index=False), dosage.T, strict=True):
            fields = [str(row.CHR), str(row.POS), row.SNPID, row.NEA, row.EA, ".", "PASS", ".", "GT"]
            vcf.write("\t".join([*fields, *gt[genotypes]]) + "\n")


def write_phenotypes(directory, rng, variants, ids, dosage):
    size = len(ids)
    anchors = variants.POS.eq(50_001)
    genetic_sbp = (dosage[:, anchors] - 2 * .32) @ CAUSAL_EFFECTS
    age = rng.integers(35, 75, size)
    pc = rng.normal(size=size)
    sbp = genetic_sbp + .022 * (age - 55) + .2 * pc + rng.normal(0, .82, size)
    dbp = .45 * sbp + rng.normal(0, .88, size)
    roster = pd.DataFrame({"IID": ids})
    covariates = roster.assign(age=age, PC1=pc)
    covariates["age"] = covariates["age"].astype("Int64")
    covariates.loc[0, "age"] = pd.NA

    measurements, medications = [], []
    for visit, date in [("V0", "2024-01-10"), ("V1", "2025-01-10")]:
        treated = rng.random(size) < .24
        labels = np.where(treated, "yes", "no").astype(object)
        labels[1] = "unknown"
        measurements.append(roster.assign(VISIT=visit, visit_date=date,
                                          SBP=122 + 12 * sbp + rng.normal(0, 3, size) - 15 * treated,
                                          DBP=76 + 7 * dbp + rng.normal(0, 2, size) - 10 * treated))
        medications.append(roster.assign(VISIT=visit, treatment=labels))
    tables = {"roster": roster, "covariates": covariates, "measurements": pd.concat(measurements),
              "medications": pd.concat(medications)}
    for name, table in tables.items():
        table.sample(frac=1, random_state=SEED).to_csv(directory / f"{name}.tsv", sep="\t", index=False)

    spec = {
        "roster": {"source": "roster.tsv"},
        "participant_tables": {"covariates": {"source": "covariates.tsv",
                                               "covariates": dict.fromkeys(COVARIATES, "quantitative")}},
        "measurements": {"source": "measurements.tsv", "dates": ["visit_date"],
                         "traits": {"SBP": "quantitative", "DBP": "quantitative"}},
        "visit_tables": {"medication": {"source": "medications.tsv", "covariates": {"treatment": "categorical"},
                                        "missing": {"treatment": ["unknown"]}}},
        "adjustments": {
            f"{trait}_adj": {"field": trait, "medication": "treatment", "method": "add",
                             "labels": ["no", "yes"], "value": offset}
            for trait, offset in [("SBP", 15), ("DBP", 10)]
        },
        "derivations": {"mean": {"rule": "mean", "fields": ["SBP_adj", "DBP_adj"]}},
    }
    (directory / "study.yaml").write_text(yaml.safe_dump(spec, sort_keys=False), encoding="utf-8")
