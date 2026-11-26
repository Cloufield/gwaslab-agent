"""Use tiny local references to exercise the harmonization decision tree."""

import pandas as pd
import pytest

from _support.workflow_evidence import observe
from gwaslab_agent.common.log import Log
from gwaslab_agent.harmonize.assign_rsid import _assign_rsid
from gwaslab_agent.harmonize.check_ref import _check_ref
from gwaslab_agent.harmonize.harmonize import _prepare_rsid_overwrite
from gwaslab_agent.harmonize.infer_af import _infer_strand, _infer_strand_with_annotation
from gwaslab_agent.qc.fix_sumstats import fix_id
from gwaslab_agent.qc.flip import flip_allele_stats
from gwaslab_agent.schema import status


@pytest.mark.docs_case("gwaslab_agent.harmonize.check_ref", "harm-fasta-match", "harm-fasta-swap", "harm-fasta-rc",
                       "harm-fasta-rc-swap", "harm-fasta-ambiguous", "harm-fasta-rc-ambiguous",
                       "harm-fasta-equal", "harm-fasta-rc-equal", "harm-fasta-mismatch",
                       "harm-fasta-no-reference", "harm-fasta-row-skip")
def test_fasta_alignment_and_correction(tmp_path, docs_case):
    """Check the reference sequence first, then apply the supported allele and effect corrections."""
    sequence = "AG" * 40
    fasta = tmp_path / "ref.fa"
    fasta.write_text(f">1\n{sequence}\n")
    fixtures = [
        ("NEA matches", 1, 1, "C", "A", "match", "C", "A", "match", "none", False, "harm-fasta-match"),
        ("EA matches", 1, 3, "A", "C", "flip", "C", "A", "match", "swapped", True, "harm-fasta-swap"),
        ("Reverse complement of NEA matches", 1, 5, "C", "T", "rc", "G", "A", "match", "rc", False, "harm-fasta-rc"),
        ("Reverse complement of EA matches", 1, 7, "T", "C", "rc_flip", "G", "A", "match",
         "swapped|rc", True, "harm-fasta-rc-swap"),
        ("Both match, different lengths", 1, 9, "AG", "A", "ambiguous", "AG", "A", "ambiguous",
         "none", False, "harm-fasta-ambiguous"),
        ("Both reverse complements match, different lengths", 1, 11, "CT", "T", "rc_ambiguous", "CT", "T",
         "rc_ambiguous", "none", False, "harm-fasta-rc-ambiguous"),
        ("Equal direct matches", 1, 13, "A", "A", "unchecked", "A", "A", "unchecked", "none", False, "harm-fasta-equal"),
        ("Equal reverse matches", 1, 15, "T", "T", "unchecked", "T", "T", "unchecked", "none", False, "harm-fasta-rc-equal"),
        ("No direct or reverse match", 1, 17, "G", "C", "not_on_ref", "G", "C", "not_on_ref",
         "none", False, "harm-fasta-mismatch"),
        ("Chromosome absent from FASTA", 2, 1, "C", "A", "no_ref", "C", "A", "no_ref",
         "none", False, "harm-fasta-no-reference"),
        ("Position missing", 1, None, "C", "A", "unchecked", "C", "A", "unchecked",
         "none", False, "harm-fasta-row-skip"),
    ]
    rows = []
    for label, chrom, pos, ea, nea, initial, out_ea, out_nea, align, fixed, flip, branch in fixtures:
        rows.append((label, [branch], {"CHR": chrom, "POS": pos, "EA": ea, "NEA": nea}, {
            "Alignment before correction": initial, "EA": out_ea, "NEA": out_nea,
            "BETA": -.25 if flip else .25, "EAF": .75 if flip else .25,
            "STATUS.align": align, "STATUS.fixed": fixed,
            "STATUS.source": "unchecked" if initial == "unchecked" else "fasta",
        }))
    docs_case.describe_workflow({"Reference": {"CHR 1": "AG repeated 40 times"}, "Input BETA": .25, "Input EAF": .25},
                                rows)
    frame = pd.DataFrame.from_dict({label: data for label, _, data, _ in rows}, orient="index")
    frame["POS"] = frame["POS"].astype("Int64")
    frame = frame.assign(BETA=.25, EAF=.25, STATUS=status.new(frame.index), Condition=frame.index)
    log = Log(verbose=False)
    checked = _check_ref(frame, ref_seq=str(fasta), log=log, log_run_plan=False)
    initial = status.get(checked.set_index("Condition")["STATUS"], "align")
    corrected = flip_allele_stats(checked, log=log).set_index("Condition")
    output = observe(corrected, ("EA", "NEA", "BETA", "EAF"), ("align", "fixed", "source"))
    docs_case.verify({label: {"Alignment before correction": initial[label], **values}
                      for label, values in output.items()})


@pytest.mark.docs_case("gwaslab_agent.harmonize.infer_af", "harm-af-non-pal", "harm-pal-forward", "harm-pal-reverse",
                       "harm-pal-study-maf", "harm-pal-ref-maf", "harm-pal-no-eaf", "harm-pal-no-raf",
                       "harm-pal-blocked", "harm-pal-ineligible")
def test_palindrome_frequency_inference_and_correction(docs_case):
    """Compare annotated frequencies, and reverse the effects only on the supported reverse strand."""
    fixtures = [
        ("Non-palindromic SNP without RAF", "C", "A", .25, None, "match", "unchecked",
         "not_applicable", "unchecked", "harm-af-non-pal"),
        ("Forward supported", "T", "A", .25, .25, "match", "unchecked",
         "forward", "unchecked", "harm-pal-forward"),
        ("Reverse supported", "T", "A", .75, .25, "match", "unchecked",
         "reverse", "unchecked", "harm-pal-reverse"),
        ("Study MAF too high", "T", "A", .50, .25, "not_on_ref", "unchecked",
         "maf_too_high", "unchecked", "harm-pal-study-maf"),
        ("Reference MAF too high", "G", "C", .25, .50, "match", "unchecked",
         "maf_too_high", "unchecked", "harm-pal-ref-maf"),
        ("No study frequency", "T", "A", None, .25, "match", "unchecked",
         "unchecked", "unchecked", "harm-pal-no-eaf"),
        ("No reference frequency", "T", "A", .25, None, "match", "unchecked",
         "not_in_panel", "not_found", "harm-pal-no-raf"),
        ("Incompatible alignment", "T", "A", .25, .25, "not_on_ref", "unchecked",
         "blocked", "unchecked", "harm-pal-blocked"),
        ("Already resolved strand", "T", "A", .75, .25, "match", "forward",
         "forward", "unchecked", "harm-pal-ineligible"),
    ]
    rows = []
    for name, ea, nea, eaf, raf, align, prior, strand, panel, branch in fixtures:
        reverse = strand == "reverse"
        rows.append((name, [branch], {"EA": ea, "NEA": nea, "EAF": eaf, "RAF": raf,
                                      "STATUS.align": align, "STATUS.strand": prior}, {
            "EA": ea, "NEA": nea, "BETA": -.25 if reverse else .25, "EAF": .25 if reverse else eaf,
            "STATUS.strand": strand, "STATUS.panel": panel,
            "STATUS.fixed": "strand_flipped" if reverse else "none",
        }))
    docs_case.describe_workflow({"Input BETA": .25, "Study and panel MAF cutoffs": .40,
                                 "Reference input": "Pre-annotated RAF, no VCF extraction"}, rows)
    frame = pd.DataFrame.from_dict({label: data for label, _, data, _ in rows}, orient="index")
    codes = status.new(frame.index)
    for name, _, _, _, _, align, prior, *_ in fixtures:
        codes = status.set(codes, frame.index == name, align=align, strand=prior, source="fasta", allele="snp")
    frame = frame.assign(CHR=1, POS=range(1, len(frame) + 1), BETA=.25, STATUS=codes, ALLELE_FLIPPED=False)
    log = Log(verbose=False)
    corrected = flip_allele_stats(_infer_strand(frame, log=log), log=log)
    twice = flip_allele_stats(corrected, log=log)
    cols, fields = ("EA", "NEA", "BETA", "EAF"), ("strand", "panel", "fixed")
    docs_case.verify(observe(corrected, cols, fields))
    assert observe(twice, cols, fields) == observe(corrected, cols, fields)


@pytest.mark.docs_case("gwaslab_agent.harmonize.infer_af", "harm-indel-direct-only", "harm-indel-swapped-only",
                       "harm-indel-two-records", "harm-indel-keep", "harm-indel-swap", "harm-indel-unresolved",
                       "harm-indel-no-eaf", "harm-indel-no-raf", "harm-indel-maf", "harm-indel-ineligible",
                       "harm-af-direct", "harm-af-swapped", "harm-af-no-match", "harm-af-duplicate")
def test_indel_panel_candidates_and_orientation(tmp_path, docs_case):
    """Read a local lookup table, compare each candidate's AF, and apply the supported correction."""
    fixtures = [
        ("Direct candidate supports current order", .125, [.125], [], "ambiguous", "keep",
         ["harm-indel-direct-only", "harm-indel-keep", "harm-af-direct"]),
        ("Direct candidate supports swapped order", .875, [.125], [], "ambiguous", "swap",
         ["harm-indel-direct-only", "harm-indel-swap"]),
        ("Single-record difference at the tolerance", .375, [.125], [], "ambiguous", "unresolved",
         ["harm-indel-direct-only", "harm-indel-unresolved"]),
        ("Swapped-only AF is the NEA frequency: study disagrees", .875, [], [.875], "ambiguous", "unresolved",
         ["harm-indel-swapped-only", "harm-af-swapped", "harm-indel-unresolved"]),
        ("Swapped-only AF is the NEA frequency: study agrees", .125, [], [.875], "ambiguous", "swap",
         ["harm-indel-swapped-only", "harm-af-swapped", "harm-indel-swap"]),
        ("Duplicate direct key keeps its first AF (zero)", .125, [0., .875], [], "ambiguous", "keep",
         ["harm-af-duplicate", "harm-af-direct", "harm-indel-keep"]),
        ("Two records favor current order", .875, [.875], [0.], "ambiguous", "keep",
         ["harm-indel-two-records", "harm-indel-keep"]),
        ("Two records favor swapped order", .125, [0.], [.875], "ambiguous", "swap",
         ["harm-indel-two-records", "harm-indel-swap"]),
        ("Two records tie at zero difference", .125, [.125], [.875], "ambiguous", "keep",
         ["harm-indel-two-records", "harm-indel-keep"]),
        ("Two records outside tolerance", .375, [.0625], [.0625], "ambiguous", "unresolved",
         ["harm-indel-two-records", "harm-indel-unresolved"]),
        ("Matching site has no allele-pair match", .125, [], [], "ambiguous", "not_found",
         ["harm-indel-no-raf", "harm-af-no-match"]),
        ("Missing EAF", None, [.125], [], "ambiguous", "unchecked", ["harm-indel-no-eaf"]),
        ("Direct RAF MAF blocks a perfect swapped match", .875, [.50], [.125], "ambiguous", "maf_too_high",
         ["harm-indel-maf", "harm-indel-two-records"]),
        ("Reverse-complement ambiguity is ineligible", .125, [.125], [], "rc_ambiguous", "unchecked",
         ["harm-indel-ineligible"]),
    ]
    rows, panel_rows = [], []
    for pos, (label, eaf, direct, swapped, align, expected, branches) in enumerate(fixtures, 1):
        for ref, alt, values in (("TG", "T", direct), ("T", "TG", swapped)):
            panel_rows.extend({"CHR": 1, "POS": pos, "REF": ref, "ALT": alt, "AF": af} for af in values)
        if not direct and not swapped:
            panel_rows.append({"CHR": 1, "POS": pos, "REF": "T", "ALT": "A", "AF": .125})
        resolved = expected in {"keep", "swap"}
        flip = expected == "swap"
        strand = {"keep": "not_applicable", "swap": "not_applicable", "unresolved": "not_applicable",
                  "not_found": "not_in_panel"}.get(expected, expected)
        panel = {"keep": "concordant", "swap": "concordant", "unresolved": "found",
                 "not_found": "not_found"}.get(expected, "unchecked")
        rows.append((label, branches, {"POS": pos, "EAF": eaf, "Direct AF": direct, "Swapped AF": swapped,
                                      "STATUS.align": align}, {
            # RAF is the panel frequency of EA: 1 − AF for a swapped-only (REF=EA) record
            "RAF": direct[0] if direct else (1 - swapped[0] if swapped else None),
            "EA": "TG" if flip else "T", "NEA": "T" if flip else "TG",
            "BETA": -.25 if flip else .25, "EAF": 1 - eaf if flip else eaf,
            "STATUS.align": "match" if resolved else align, "STATUS.strand": strand, "STATUS.panel": panel,
            "STATUS.source": "panel_af" if resolved else "fasta", "STATUS.fixed": "swapped" if flip else "none",
        }))
    docs_case.describe_workflow({"Input": "CHR 1, EA=T, NEA=TG, BETA=0.25",
                                 "Reference input": "Local allele-keyed TSV lookup, no VCF extraction",
                                 "DAF tolerance": .25, "Study and panel MAF cutoffs": .40}, rows)
    lookup = tmp_path / "af.tsv"
    pd.DataFrame(panel_rows).to_csv(lookup, sep="\t", index=False)
    frame = pd.DataFrame.from_dict({label: data for label, _, data, _ in rows}, orient="index")
    codes = status.set(status.new(frame.index), align="ambiguous", source="fasta", allele="deletion")
    codes = status.set(codes, frame["STATUS.align"] == "rc_ambiguous", align="rc_ambiguous")
    frame = frame[["POS", "EAF"]].assign(CHR=1, EA="T", NEA="TG", BETA=.25, STATUS=codes, Condition=frame.index)
    log = Log(verbose=False)
    inferred = _infer_strand_with_annotation(frame, path=str(lookup), daf_tolerance=.25, log=log, log_run_plan=False)
    result = flip_allele_stats(inferred, log=log).set_index("Condition")
    docs_case.verify(observe(result, ("RAF", "EA", "NEA", "BETA", "EAF"),
                             ("align", "strand", "panel", "source", "fixed")))


@pytest.mark.docs_case("gwaslab_agent.harmonize.assign_rsid", "harm-rsid-assigned", "harm-rsid-missing",
                       "harm-rsid-ineligible", "harm-rsid-kept", "harm-rsid-empty", "harm-rsid-invalid", "harm-rsid-all")
def test_rsid_lookup_respects_overwrite_and_eligibility(tmp_path, docs_case):
    """Preserve or look up existing IDs according to the overwrite option, then compare both allele orders."""
    cases = [
        ("Valid rsID", 100, "G", "rs1", ["harm-rsid-kept"], ("rs1", "original"), ("rs1", "original"), ("rs100", "assigned")),
        ("Invalid rsID", 200, "G", "bad", ["harm-rsid-kept"], ("bad", "invalid"), ("rs200", "assigned"), ("rs200", "assigned")),
        ("Missing rsID, swapped alleles", 300, "G", None, ["harm-rsid-assigned"], *([("rs300", "assigned")] * 3)),
        ("No match for allele pair", 400, "C", None, ["harm-rsid-missing"], *([(None, "missing")] * 3)),
        ("Ineligible coordinates", 500, "G", "rs5", ["harm-rsid-ineligible"], *([("rs5", "original")] * 3)),
    ]
    modes = ("empty", "invalid", "all")
    ref = pd.DataFrame({"CHR": 1, "POS": [100, 200, 300, 400, 500],
                        "REF": ["A", "A", "G", "A", "A"], "ALT": ["G", "G", "A", "G", "G"],
                        "rsID": ["rs100", "rs200", "rs300", "rs400", "rs500"]})
    rows = []
    for name, pos, ea, rsid, branches, *outcomes in cases:
        for mode, (out_id, field) in zip(modes, outcomes):
            rows.append((f"{name} ({mode})", [f"harm-rsid-{mode}", *branches],
                         {"POS": pos, "EA": ea, "rsID": rsid},
                         {"rsID": out_id, "STATUS.rsid": field}))
    docs_case.describe_workflow({"Study": "CHR 1, NEA=A", "Local lookup": ref.to_dict("records")}, rows)
    lookup = tmp_path / "rsid.tsv"
    ref.to_csv(lookup, sep="\t", index=False)
    frame = pd.DataFrame.from_dict({name: {"POS": pos, "EA": ea, "rsID": rsid}
                                    for name, pos, ea, rsid, *_ in cases}, orient="index")
    frame = frame.assign(CHR=1, NEA="A", Condition=frame.index)
    codes = status.set(status.new(frame.index), chr="valid", pos="valid", allele="snp")
    codes = status.set(codes, frame["POS"] == 500, pos="invalid")
    codes = status.set(codes, frame["rsID"].str.startswith("rs", na=False), rsid="original")
    frame["STATUS"] = status.set(codes, frame["rsID"].eq("bad"), rsid="invalid")
    frame["rsID"] = frame["rsID"].astype("string")
    log = Log(verbose=False)
    observed = {}
    for mode in modes:
        prepared = _prepare_rsid_overwrite(frame.copy(), overwrite=mode, log=log)
        out = _assign_rsid(prepared, path=str(lookup), lookup_path=None, overwrite="empty", log=log, log_run_plan=False)
        observed.update({f"{label} ({mode})": value for label, value in
                         observe(out.set_index("Condition"), ("rsID",), ("rsid",)).items()})
    docs_case.verify(observed)


@pytest.mark.docs_case("gwaslab_agent.qc.fix_sumstats", "harm-snpid-full", "harm-snpid-coordinates", "harm-snpid-ineligible")
def test_rebuild_snpids_from_harmonized_or_coordinate_status(docs_case):
    """Build the full ID only for harmonized rows and leave ineligible coordinates alone."""
    rows = [
        ("Harmonized row", ["harm-snpid-full"], {"POS": 100, "SNPID": "old"},
         {"SNPID": "1:100:A:G", "STATUS.snpid": "built_full"}),
        ("Valid coordinates only", ["harm-snpid-coordinates"], {"POS": 200, "SNPID": "old"},
         {"SNPID": "1:200", "STATUS.snpid": "built_chrpos"}),
        ("Invalid coordinate status", ["harm-snpid-ineligible"], {"POS": 300, "SNPID": "old"},
         {"SNPID": "old", "STATUS.snpid": "other"}),
    ]
    docs_case.describe_workflow({"Input": "CHR 1, NEA=A, EA=G", "Options": "fixid=True, fixsep=True, overwrite=True"}, rows)
    frame = pd.DataFrame.from_dict({name: data for name, _, data, _ in rows}, orient="index")
    frame = frame.assign(CHR=1, NEA="A", EA="G")
    codes = status.set(status.new(frame.index), chr="valid", pos="valid", allele="snp")
    codes = status.set(codes, frame["POS"] == 100, align="match", strand="not_applicable")
    frame["STATUS"] = status.set(codes, frame["POS"] == 300, pos="invalid")
    out = fix_id(frame, fixid=True, fixsep=True, overwrite=True, log=Log(verbose=False))
    docs_case.verify(observe(out, ("SNPID",), ("snpid",)))


@pytest.mark.docs_case("gwaslab_agent.sumstats.mixins.harmonize", "harm-fasta-skip", "harm-af-skip", "harm-rsid-skip")
def test_harmonize_skips_unconfigured_reference_stages(docs_case):
    """Harmonize without references finishes sorting without writing reference statuses."""
    from gwaslab_agent.sumstats.sumstats import Sumstats

    data = {"SNPID": "kept-id", "CHR": 1, "POS": 10, "EA": "T", "NEA": "A", "BETA": .25, "EAF": .75}
    rows = [
        ("FASTA not supplied", ["harm-fasta-skip"], data,
         {"EA": "T", "NEA": "A", "STATUS.align": "unchecked", "STATUS.source": "unchecked"}),
        ("Frequency panel not supplied", ["harm-af-skip"], data,
         {"BETA": .25, "EAF": .75, "STATUS.strand": "unchecked"}),
        ("rsID reference not supplied", ["harm-rsid-skip"], data,
         {"SNPID": "kept-id", "STATUS.rsid": "unchecked", "Harmonization finished": True}),
    ]
    docs_case.describe_workflow({"Options": "basic_check=False, remove=False"}, rows)
    study = Sumstats(pd.DataFrame([data]), fmt="gwaslab", verbose=False)
    study["STATUS"] = status.new(1)
    study.harmonize(basic_check=False, remove=False, verbose=False)
    actual = observe(study.data, list(data), ("align", "source", "strand", "rsid"))[0]
    actual["Harmonization finished"] = study.meta["is_harmonised"]
    docs_case.verify({label: {key: actual[key] for key in expected}
                      for label, _, _, expected in rows})
