"""Small, deterministic examples for the QC workflow decision tree."""

import pandas as pd
import pytest

from _support.workflow_evidence import observe
from gwaslab_agent.common.log import Log
from gwaslab_agent.qc.fix_allele import fix_allele, normalize_allele
from gwaslab_agent.qc.fix_chr_pos import fix_chr, fix_pos
from gwaslab_agent.qc.fix_sumstats import fix_id, remove_dup
from gwaslab_agent.qc.sanity_check import check_sanity
from gwaslab_agent.qc.sort import sort_coordinate
from gwaslab_agent.schema import status


@pytest.mark.docs_case("gwaslab_agent.qc.fix_sumstats", "qc-id-chrpos", "qc-id-other", "qc-id-missing",
                       "qc-rsid-original", "qc-rsid-invalid", "qc-rsid-missing", "qc-id-absent")
def test_classify_variant_ids(docs_case):
    """The two ID columns are classified independently."""
    rows = [
        ("Coordinate SNPID and numeric rsID", ["qc-id-chrpos", "qc-rsid-original"],
         {"SNPID": "1:42:A:G", "rsID": "rs42"}, {"STATUS.snpid": "chrpos", "STATUS.rsid": "original"}),
        ("Other SNPID and invalid rsID", ["qc-id-other", "qc-rsid-invalid"],
         {"SNPID": "variant42", "rsID": "variant42"}, {"STATUS.snpid": "other", "STATUS.rsid": "invalid"}),
        ("Missing-value strings", ["qc-id-missing", "qc-rsid-missing"],
         {"SNPID": "NA", "rsID": "null"}, {"STATUS.snpid": "missing", "STATUS.rsid": "missing"}),
        ("Both ID columns absent", ["qc-id-absent"], {}, {"STATUS.snpid": "unchecked", "STATUS.rsid": "unchecked"}),
    ]
    docs_case.describe_workflow({}, rows)
    frame = pd.DataFrame.from_dict({label: data for label, _, data, _ in rows[:3]}, orient="index")
    frame["STATUS"] = status.new(frame.index)
    absent = pd.DataFrame({"STATUS": status.new(1).array}, index=[rows[-1][0]])
    log = Log(verbose=False)
    docs_case.verify(observe(fix_id(frame, log=log), fields=("snpid", "rsid"))
                     | observe(fix_id(absent, log=log), fields=("snpid", "rsid")))


@pytest.mark.docs_case("gwaslab_agent.qc.fix_chr_pos", "qc-chr-valid", "qc-chr-bounds", "qc-chr-remove",
                       "qc-chr-keep", "qc-pos-valid", "qc-pos-bounds", "qc-pos-remove",
                       "qc-pos-unparseable", "qc-pos-missing")
def test_coordinate_boundaries_and_removal(docs_case):
    """Invalid coordinates can survive with remove=False, except for hard bounds."""
    chroms = [
        ("chrX becomes 23", "chrX", ["qc-chr-valid"], {"CHR": 23, "STATUS.chr": "valid"}),
        ("Chromosome below minimum", "0", ["qc-chr-bounds"], "Removed"),
        ("Unrecognized chromosome", "chrUnknown", ["qc-chr-keep"], {"CHR": None, "STATUS.chr": "invalid"}),
        ("Missing chromosome", None, ["qc-chr-keep"], {"CHR": None, "STATUS.chr": "invalid"}),
    ]
    positions = [
        ("Thousands separator", "1,234", ["qc-pos-valid"], {"POS": 1234, "STATUS.pos": "valid"}),
        ("Lower bound", "0", ["qc-pos-bounds"], "Removed"),
        ("Upper bound", "250000000", ["qc-pos-bounds"], "Removed"),
        ("Unparseable position", "bad", ["qc-pos-unparseable"], {"POS": None, "STATUS.pos": "invalid"}),
        ("Missing position", None, ["qc-pos-missing"], {"POS": None, "STATUS.pos": "unchecked"}),
    ]
    rows, runs = [], []
    for col, check, scenarios in (("CHR", fix_chr, chroms), ("POS", fix_pos, positions)):
        for remove in (False, True):
            inputs = {}
            for name, value, branches, expected in scenarios:
                label = f"{name} (remove={remove})"
                inputs[label] = value
                if remove and isinstance(expected, dict) and expected[col] is None:
                    branches = ["qc-chr-remove" if col == "CHR" else "qc-pos-remove"]
                    expected = "Removed"
                rows.append((label, branches, {col: value}, expected))
            runs.append((col, check, inputs, remove))
    docs_case.describe_workflow({"Species": "Human", "POS bounds (exclusive)": [0, 250_000_000]}, rows)
    observed = {}
    for col, check, inputs, remove in runs:
        frame = pd.DataFrame({col: pd.Series(inputs, dtype="string")})
        frame["STATUS"] = status.new(frame.index)
        result = observe(check(frame, remove=remove, log=Log(verbose=False)), (col,), (col.lower(),))
        observed.update({label: result.get(label, "Removed") for label in inputs})
    docs_case.verify(observed)


@pytest.mark.docs_case("gwaslab_agent.qc.sanity_check", "qc-stat-pass", "qc-stat-drop-row", "qc-stat-drop-column",
                       "qc-stat-skip")
def test_statistic_ranges_remove_rows_flag_or_drop_columns(docs_case):
    """A partially invalid column can filter rows. An entirely invalid column is dropped."""
    base = {"P": .1, "EAF": .2, "SE": .05, "N": 100}
    rows = [
        ("Valid row", ["qc-stat-pass", "qc-stat-skip"], base, {"Default": "Kept", "STATUS.stats": "none"}),
        ("Missing P", ["qc-stat-drop-row"], base | {"P": None}, {"Default": "Removed", "STATUS.stats": "p_range"}),
        ("Unparseable SE", ["qc-stat-drop-row"], base | {"SE": "bad"}, {"Default": "Removed", "STATUS.stats": "effect_range"}),
        ("P above 1", ["qc-stat-drop-row"], base | {"P": 1.5}, {"Default": "Removed", "STATUS.stats": "p_range"}),
        ("EAF below 0", ["qc-stat-drop-row"], base | {"EAF": -.1}, {"Default": "Removed", "STATUS.stats": "eaf_range"}),
        ("Negative N", ["qc-stat-drop-row"], base | {"N": -5}, {"Default": "Removed", "STATUS.stats": "n_range"}),
    ]
    columns = [
        ("All EAF values missing", [None, None]),
        ("All EAF values outside range", [-.1, 1.5]),
    ]
    docs_case.describe_workflow(
        {"Default": "check_sanity (as used by Basic QC)", "Status flags": "check_sanity(remove=False)",
         "MAF column": "Absent"},
        rows + [(name, ["qc-stat-drop-column"], {"EAF": data}, {"EAF present": False, "Rows kept": 2})
                for name, data in columns],
    )
    frame = pd.DataFrame.from_dict({name: data for name, _, data, _ in rows}, orient="index")
    frame["STATUS"] = status.new(frame.index)
    log = Log(verbose=False)
    default = check_sanity(frame.copy(), log=log)
    flagged = observe(check_sanity(frame.copy(), remove=False, log=log), fields=("stats",))
    observed = {name: {"Default": "Kept" if name in default.index else "Removed", **flagged[name]}
                for name in frame.index}
    for name, data in columns:
        out = check_sanity(pd.DataFrame({"EAF": data, "P": [.1, .2], "STATUS": status.new(2).array}), log=log)
        observed[name] = {"EAF present": "EAF" in out, "Rows kept": len(out)}
    docs_case.verify(observed)


@pytest.mark.docs_case("gwaslab_agent.qc.fix_allele", "qc-allele-removed", "qc-allele-checked",
                       "qc-allele-missing", "qc-allele-non-acgt", "qc-allele-same",
                       "qc-allele-multi", "qc-allele-snp", "qc-allele-indel", "qc-allele-empty")
def test_classify_alleles_and_remove_invalid_rows(docs_case):
    """Types are assigned to unchecked rows and invalid alleles can be removed."""
    fixtures = [
        ("Single bases", "a", "g", "snp", "qc-allele-snp"),
        ("Multi-base substitution", "AC", "GT", "mnp", "qc-allele-multi"),
        ("Long indel", "AC", "GTC", "long_indel", "qc-allele-multi"),
        ("Insertion", "AC", "A", "insertion", "qc-allele-indel"),
        ("Deletion", "A", "AC", "deletion", "qc-allele-indel"),
        ("Empty allele", "", "A", "indel", "qc-allele-empty"),
        ("Missing allele", None, "A", "missing", "qc-allele-missing"),
        ("Non-ACGT allele", "R", "A", "non_acgt", "qc-allele-non-acgt"),
        ("Equal alleles", "A", "A", "same", "qc-allele-same"),
        ("Previously classified", "T", "A", "mnp", "qc-allele-checked"),
    ]
    rows = []
    for name, ea, nea, kind, branch in fixtures:
        invalid = name in {"Missing allele", "Non-ACGT allele", "Equal alleles"}
        branches = [branch, "qc-allele-removed"] if invalid else [branch]
        rows.append((name, branches, {"EA": ea, "NEA": nea}, {
            "EA": "N" if ea is None else ea.upper(), "NEA": nea.upper(),
            "STATUS.allele": kind, "With remove=True": "Removed" if invalid else "Kept",
        }))
    docs_case.describe_workflow({"Previously classified row": "STATUS.allele=mnp"}, rows)
    frame = pd.DataFrame.from_dict({name: data for name, _, data, _ in rows}, orient="index")
    frame["STATUS"] = status.set(status.new(frame.index), frame.index == "Previously classified", allele="mnp")
    log = Log(verbose=False)
    filtered = fix_allele(frame.copy(), remove=True, log=log)
    classified = observe(fix_allele(frame.copy(), remove=False, log=log), ("EA", "NEA"), ("allele",))
    docs_case.verify({label: values | {"With remove=True": "Kept" if label in filtered.index else "Removed"}
                      for label, values in classified.items()})


@pytest.mark.docs_case("gwaslab_agent.qc.fix_allele", "qc-normalize-trim", "qc-normalize-type",
                       "qc-normalize-ineligible", "qc-normalize-unchanged")
def test_normalization_shifts_pos_and_clears_stale_status(docs_case):
    """Trim shared bases and clear status fields that refer to the old alleles."""
    rows = [
        ("Common prefix and suffix", ["qc-normalize-trim", "qc-normalize-type"],
         {"POS": 100, "EA": "ACT", "NEA": "AGT"},
         {"POS": 101, "EA": "C", "NEA": "G", "STATUS.allele": "snp",
          "STATUS.align": "unchecked", "STATUS.fixed": "normalized"}),
        ("Already a SNP", ["qc-normalize-ineligible"], {"POS": 200, "EA": "C", "NEA": "A"},
         {"POS": 200, "EA": "C", "NEA": "A", "STATUS.allele": "snp",
          "STATUS.align": "match", "STATUS.fixed": "none"}),
        ("MNP without common ends", ["qc-normalize-unchanged"], {"POS": 300, "EA": "AC", "NEA": "GT"},
         {"POS": 300, "EA": "AC", "NEA": "GT", "STATUS.allele": "mnp",
          "STATUS.align": "match", "STATUS.fixed": "none"}),
    ]
    docs_case.describe_workflow({"Starting alignment": "match"}, rows)
    frame = pd.DataFrame.from_dict({name: data for name, _, data, _ in rows}, orient="index")
    codes = status.set(status.new(frame.index), allele="mnp")
    codes = status.set(codes, frame["POS"] == 200, allele="snp")
    frame["STATUS"] = status.set(codes, align="match")
    result = normalize_allele(frame, log=Log(verbose=False))
    docs_case.verify(observe(result, ("POS", "EA", "NEA"), ("allele", "align", "fixed")))


@pytest.mark.docs_case("gwaslab_agent.qc.fix_sumstats", "qc-dedup-removed", "qc-dedup-duplicate",
                       "qc-dedup-multiallelic", "qc-dedup-unique", "qc-sort-genomic")
def test_duplicate_selection_and_coordinate_sorting(docs_case):
    """Keep the lower P value, flag the surviving representative, and sort by position."""
    inputs = [
        ("Second locus", 200, "A", .03, "unique", "unique", ["qc-dedup-unique"]),
        ("Duplicate with higher P", 100, "A", .04, "Removed", "Removed", ["qc-dedup-removed"]),
        ("Duplicate with lower P", 100, "A", .01, "duplicate_kept", "multiallelic",
         ["qc-dedup-duplicate", "qc-dedup-multiallelic"]),
        ("Different allele at same site", 100, "C", .02, "unique", "Removed", ["qc-dedup-removed"]),
    ]
    rows = [(name, branches, {"POS": pos, "EA": ea, "P": p}, {"Allele key": first, "Including site key": final})
            for name, pos, ea, p, first, final, branches in inputs]
    rows.append(("Genomic order after site deduplication", ["qc-sort-genomic"], [200, 100], [100, 200]))
    docs_case.describe_workflow({"CHR": 1, "NEA": "G"}, rows)
    frame = pd.DataFrame.from_dict({name: data for name, _, data, _ in rows[:-1]}, orient="index")
    frame = frame.assign(CHR=1, NEA="G", STATUS=status.new(frame.index), Condition=frame.index)
    log = Log(verbose=False)
    first_out = remove_dup(frame.copy(), mode="c", log=log).set_index("Condition")
    first = status.get(first_out["STATUS"], "dup")
    final = remove_dup(frame.copy(), mode="cm", log=log)
    site = status.get(final.set_index("Condition")["STATUS"], "dup")
    observed = {name: {"Allele key": first.get(name, "Removed"), "Including site key": site.get(name, "Removed")}
                for name in frame.index}
    observed[rows[-1][0]] = sort_coordinate(final.iloc[::-1], log=log)["POS"].tolist()
    docs_case.verify(observed)


@pytest.mark.docs_case("gwaslab_agent.qc.pipeline", "qc-normalize-disabled", "qc-dedup-skip", "qc-dedup-no-key",
                       "qc-stat-consistency")
def test_qc_workflow_switches_and_consistency_log(docs_case):
    """Optional steps leave the source rows intact. Consistency checks report in the log."""
    from gwaslab_agent.qc.pipeline import _run_qc_core
    from gwaslab_agent.qc.sanity_check import check_data_consistency

    variant = {"CHR": 1, "POS": 100, "EA": "ACT", "NEA": "AGT"}
    counts = {"SNPID": "v1", "N": 100, "N_CASE": 30, "N_CONTROL": 40}
    rows = [
        ("Normalization disabled", ["qc-normalize-disabled"], variant, variant),
        ("Duplicate check disabled", ["qc-dedup-skip"], [variant, variant], {"Rows kept": 2}),
        ("All deduplication keys unavailable", ["qc-dedup-no-key"], {"P": [.1, .2]},
         {"STATUS.dup": ["unchecked", "unchecked"]}),
        ("N differs from N_CASE + N_CONTROL", ["qc-stat-consistency"], counts,
         {"Discrepancy logged": True, "Input unchanged": True}),
    ]
    docs_case.describe_workflow({"QC options": "normalize=False, remove_dup=False"}, rows)
    frame = pd.DataFrame([variant, variant]).assign(STATUS=status.new(2))
    out = _run_qc_core(frame, normalize=False, remove_dup=False, log=Log(verbose=False))
    no_keys = remove_dup(pd.DataFrame({"P": [.1, .2], "STATUS": status.new(2)}), log=Log(verbose=False))
    counts_frame = pd.DataFrame([counts]).assign(STATUS=status.new(1))
    log = Log(verbose=False)
    before = counts_frame.copy()
    check_data_consistency(counts_frame, log=log)
    docs_case.verify({
        rows[0][0]: out[list(variant)].iloc[0].to_dict(),
        rows[1][0]: {"Rows kept": len(out)},
        rows[2][0]: {"STATUS.dup": status.get(no_keys["STATUS"], "dup").tolist()},
        rows[3][0]: {"Discrepancy logged": "Potentially inconsistent: 1 variant(s)" in log.log_text,
                     "Input unchanged": counts_frame.equals(before)},
    })
