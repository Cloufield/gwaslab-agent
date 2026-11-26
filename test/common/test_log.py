"""common/log: one record list, levels, sink, muting, step index and events (ARCHITECTURE.md §5.4)."""

import io
import pickle

import pandas as pd

from gwaslab_agent.common.log import Log, log_to


def test_records_render_log_text():
    log = Log(sink=io.StringIO())
    log.write("a", 1)
    log.write("b", end="", show_time=False)
    log.write("c", show_time=False)
    assert [r["level"] for r in log.records] == ["info"] * 3
    assert log.log_text.endswith(" a 1\nbc\n")
    assert log.records[0]["time"] is not None and log.records[1]["time"] is None


def test_levels_and_visibility():
    out = io.StringIO()
    log = Log(sink=out)
    log.write("hidden", verbose=False)
    log.warning("careful", verbose=False)
    log.error("broken", verbose=False)
    shown = out.getvalue()
    assert "hidden" not in shown
    assert "#WARNING! careful" in shown and "#ERROR! broken" in shown
    assert "hidden" in log.log_text


def test_verbose_on_the_log_and_muted():
    out = io.StringIO()
    quiet = Log(verbose=False, sink=out)
    quiet.write("x")
    log = Log(sink=out)
    with log.muted():
        log.write("y")
    log.write("z")
    assert "x" not in out.getvalue() and "y" not in out.getvalue() and "z" in out.getvalue()
    assert "y" in log.log_text


def test_log_to_sets_the_sink_for_logs_without_one(capsys):
    target = io.StringIO()
    with log_to(target):
        Log().write("to target")
    Log().write("to stdout")
    assert "to target" in target.getvalue()
    assert "to target" not in capsys.readouterr().out


def test_step_index_and_for_step():
    log = Log(sink=io.StringIO())
    log.write("before")
    log.step = 0
    log.write("inside")
    log.step = None
    assert log.for_step(0).endswith(" inside\n")
    assert "before" not in log.for_step(0)


def test_helpers_emit_events():
    log = Log(sink=io.StringIO())
    log.step = 3
    log.log_variants_removed(5, reason="with bad CHR")
    log.log_column_added("MLOG10P")
    log.log_datatype_change("POS", "float64", "Int64")
    log.log_datatype_change("CHR", "object", "Int64", status="attempt")
    assert [e["kind"] for e in log.events] == ["rows_removed", "column_added", "column_changed"]
    assert log.events[0] == {"kind": "rows_removed", "step": 3, "op": None, "n": 5, "reason": "with bad CHR"}
    assert " -Removed variants with bad CHR: 5" in log.log_text


def test_shape_written_once_until_it_changes():
    log = Log(sink=io.StringIO())
    df = pd.DataFrame({"A": [1, 2]})
    log.log_dataframe_shape(df)
    log.log_dataframe_shape(df)
    log.log_dataframe_shape(df.iloc[:1])
    assert log.log_text.count("Current Dataframe shape") == 2


def test_pickle_round_trip_drops_the_sink():
    log = Log(sink=io.StringIO())
    log.write("kept")
    loaded = pickle.loads(pickle.dumps(log))
    assert loaded.sink is None and "kept" in loaded.log_text


def test_legacy_pickle_state_becomes_records():
    log = Log.__new__(Log)
    log.__setstate__({"log_text": "2024/01/01 00:00:00 Sumstats Object created.\n"
                                  "2024/01/01 00:00:01 #WARNING! odd\ncontinued\n",
                      "log_entries": [], "_sumstats_obj": object()})
    assert [r["level"] for r in log.records] == ["info", "warning", "info"]
    assert log.records[2]["time"] is None
    assert log.log_text == ("2024/01/01 00:00:00 Sumstats Object created.\n"
                            "2024/01/01 00:00:01 #WARNING! odd\ncontinued\n")
    assert not hasattr(log, "_sumstats_obj")


def test_section_writes_start_and_finish_and_indents():
    log = Log(sink=io.StringIO())
    with log.section("qc.fix_chr: fix CHR", op="qc.fix_chr", version="v5") as section:
        log.write("inside")
        section.detail = "10 → 9 rows"
    lines = [r["message"] for r in log.records]
    assert lines[0] == "Start qc.fix_chr: fix CHR ... (v5)"
    assert lines[2].startswith("Finished qc.fix_chr in ") and lines[2].endswith("s: 10 → 9 rows")
    assert [r["depth"] for r in log.records] == [0, 1, 0]
    assert log.records[1]["op"] == "qc.fix_chr" and log.records[2]["op"] is None


def test_section_failure_writes_an_error_and_propagates():
    log = Log(sink=io.StringIO())
    try:
        with log.section("step"):
            raise ValueError("bad")
    except ValueError:
        pass
    assert log.records[-1]["level"] == "error" and "Failed step" in log.records[-1]["message"]
    assert log.records[-1]["depth"] == 0


def test_substep_event_and_skip_line():
    log = Log(sink=io.StringIO())
    log.log_substep("fix_chr", True)
    log.log_substep("normalize", False, reason="not requested")
    assert [(e["name"], e["ran"]) for e in log.events] == [("fix_chr", True), ("normalize", False)]
    assert " -Skipped normalize: not requested" in log.log_text
    assert "fix_chr" not in log.log_text


def test_shows_info_and_muted_if():
    log = Log(sink=io.StringIO())
    assert log.shows_info
    with log.muted_if(True):
        assert not log.shows_info
        log.write("kept, not shown")
    with log.muted_if(False):
        assert log.shows_info
    assert not Log(verbose=False).shows_info
    assert "kept, not shown" in log.log_text and "kept" not in log.sink.getvalue()


def test_op_verbose_false_mutes_the_body():
    import pandas as pd
    from gwaslab_agent.sumstats.sumstats import sumstats_from_frame

    out = io.StringIO()
    from gwaslab_agent.schema.status import new_status

    ss = sumstats_from_frame(pd.DataFrame({"CHR": ["chr1", "2"], "STATUS": new_status(2).array}),
                             log=Log(sink=out))
    ss.fix_chr(verbose=False)
    assert out.getvalue() == ""
    assert any("Start qc.fix_chr" in r["message"] for r in ss.log.records)
    ss.fix_chr()
    assert "Start qc.fix_chr" in out.getvalue()
