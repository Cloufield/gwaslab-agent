"""Assemble individual and visit tables and derive a sample-level phenotype."""

import json
from pathlib import Path

import pandas as pd
import yaml

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.io.files import read_text
from gwaslab_agent.io.samples import sample_table, write_sample_tables
from gwaslab_agent.ops.phenotype import medication_values
from gwaslab_agent.ops.visits import (
    add_columns,
    align_source,
    check_keys,
    summarize_visits,
)
from gwaslab_agent.phenotype.phenotype import Phenotype
from gwaslab_agent.schema.phenotype import prepare_fields


def _source(name, spec, visit):
    """Read only declared fields, normalizing their names before decoding values."""
    options = {"source", "rename", "traits", "covariates", "dates", "missing", "binary_labels"}
    if not isinstance(spec, dict) or "source" not in spec or set(spec) - options:
        raise InputError(f"{name}: specify source and supported field declarations")
    rename = {"#FID": "FID", "#IID": "IID", **spec.get("rename", {})}
    id_names = {"IID", "FID", "VISIT"}
    raw_ids = [col for col, dest in rename.items() if dest in id_names]
    frame = sample_table(spec["source"], id_columns=["VISIT", *raw_ids]).rename(columns=rename)
    traits, covars = dict(spec.get("traits", {})), dict(spec.get("covariates", {}))
    dates = list(spec.get("dates", []))
    keys = (["FID"] if "FID" in frame else []) + ["IID"] + (["VISIT"] if visit else [])
    columns = [*keys, *traits, *covars, *dates]
    if not frame.columns.is_unique or len(columns) != len(set(columns)):
        raise InputError(f"{name}: duplicate names or conflicting field roles {columns}")
    absent = set(columns) - set(frame)
    if absent:
        raise InputError(f"{name}: missing columns {sorted(absent)}")
    if id_names & (traits.keys() | covars.keys() | set(dates)):
        raise InputError(f"{name}: sample and visit keys are reserved")
    frame = frame[columns].copy()
    check_keys(frame, keys, name)
    try:
        frame = prepare_fields(
            frame,
            traits,
            {**covars, **dict.fromkeys(dates, "categorical")},
            spec.get("binary_labels", {}),
            spec.get("missing", {}),
        )
        for col in dates:
            frame[col] = pd.to_datetime(frame[col], format="%Y-%m-%d", errors="raise")
    except (InputError, ValueError) as exc:
        raise InputError(f"{name}: {exc}") from exc
    return frame, traits, covars


def _report(name, total, matched, outside, anchors):
    return {
        "SOURCE": name,
        "N_SOURCE": total,
        "N_MATCHED": matched,
        "N_UNMATCHED": total - matched,
        "N_OUTSIDE_ROSTER": outside,
        "N_WITHOUT_SOURCE": anchors - matched,
    }


class PhenotypeStudy:
    """A roster, one row per observed visit, and their source matching report."""

    @classmethod
    def from_config(cls, config):
        """Read the study YAML, resolving all input paths relative to that file."""
        path = Path(config)
        try:
            spec = yaml.safe_load(read_text(path))
            if not isinstance(spec, dict):
                raise InputError(f"{path}: expected a study mapping")
            sources = [
                spec["roster"],
                *spec.get("participant_tables", {}).values(),
                *spec.get("visit_tables", {}).values(),
            ]
            if spec.get("measurements") is not None:
                sources.append(spec["measurements"])
            for src in sources:
                src["source"] = path.parent / src["source"]
            return cls.from_tables(**spec)
        except (KeyError, TypeError, ValueError, AttributeError, yaml.YAMLError) as exc:
            raise InputError(f"{path}: invalid study configuration: {exc}") from exc

    @classmethod
    def from_tables(
        cls,
        *,
        roster,
        measurements=None,
        participant_tables=None,
        visit_tables=None,
        date="visit_date",
        adjustments=None,
        derivations=None,
    ):
        """Assemble declared sources (paths or DataFrames) by individual and visit.

        Each source maps 'source' to the data and may specify 'rename' (input to
        canonical names), 'traits', 'covariates', 'dates', 'missing' and
        'binary_labels'. Visit sources require VISIT. The measurement source
        defines observed visits; the roster defines the sample population.
        """
        if not isinstance(date, str) or date in ("IID", "FID", "VISIT") or not date:
            raise InputError("Choose a non-key visit date column")
        study = cls()
        participants, traits, covars = _source("roster", roster, False)
        keys = [k for k in ("FID", "IID") if k in participants]
        participants = participants.sort_values(keys).reset_index(drop=True)
        study.keys = keys
        study.date = date
        records = [_report("roster", len(participants), len(participants), 0, len(participants))]
        names = ["roster", "measurements", *(participant_tables or {}), *(visit_tables or {})]
        if len(names) != len(set(names)):
            raise InputError("Study source names must be unique")
        for name, spec in (participant_tables or {}).items():
            frame, tr, cv = _source(name, spec, False)
            aligned, outside = align_source(frame, participants, keys, name)
            participants, matched = add_columns(participants, aligned, keys, name)
            records.append(_report(name, len(frame), matched, outside, len(participants)))
            traits.update(tr)
            covars.update(cv)

        visit_keys = [*keys, "VISIT"]
        if measurements is None:
            if visit_tables or adjustments:
                raise InputError(
                    "Visit tables and medication adjustments require an anchor measurement table"
                )
            visits = (
                participants[keys]
                .iloc[:0]
                .assign(VISIT=pd.Series(dtype="string"), **{date: pd.Series(dtype="datetime64[ns]")})
            )
            visit_traits, visit_covars = {}, {}
        else:
            frame, visit_traits, visit_covars = _source("measurements", measurements, True)
            if date not in measurements.get("dates", []) or frame[date].isna().any():
                raise InputError(f"measurements: declare and supply a complete visit date ({date})")
            visits, outside = align_source(frame, participants, keys, "measurements")
            records.append(_report("measurements", len(frame), len(visits), outside, len(visits)))
        for name, spec in (visit_tables or {}).items():
            frame, tr, cv = _source(name, spec, True)
            aligned, outside = align_source(frame, participants, keys, name)
            visits, matched = add_columns(visits, aligned, visit_keys, name)
            records.append(_report(name, len(frame), matched, outside, len(visits)))
            visit_traits.update(tr)
            visit_covars.update(cv)

        study.adjustments = []
        for out, options in (adjustments or {}).items():
            required = {"field", "medication", "method"}
            if (
                not isinstance(options, dict)
                or not required <= options.keys()
                or options.keys() - (required | {"labels", "value"})
            ):
                raise InputError(f"{out}: specify field, medication, method and optional value and labels")
            field, medication = options["field"], options["medication"]
            if visit_traits.get(field) != "quantitative" or medication not in visit_covars:
                raise InputError(f"{out}: declare a quantitative visit trait and a medication covariate")
            if out in visits or out in participants or out in {"IID", "FID", "VISIT"}:
                raise InputError(f"adjustments: field already present {out}")
            values, record = medication_values(
                visits[field],
                visits[medication],
                options["method"],
                options.get("value"),
                options.get("labels", (0, 1)),
            )
            visits[out] = values
            visit_traits[out] = "quantitative"
            study.adjustments.append(dict(record, source=field, out=out))
        study.participants = participants
        study.visits = visits.sort_values([*keys, date, "VISIT"]).reset_index(drop=True)
        study.report = pd.DataFrame(records)
        study.traits, study.covariates = traits, covars
        study.visit_traits, study.visit_covariates = visit_traits, visit_covars
        study.derivations = dict(derivations or {})
        return study

    def to_phenotype(self, *, rule=None, fields=None, baseline=None, complete=None, tie_break=None):
        """Return a Phenotype for a baseline, latest complete visit or per-field mean.

        With no options, return the participant-level fields.
        Baseline selects an explicit VISIT. Latest selects the latest date on
        which all 'complete' fields are observed (defaults to 'fields'); the
        greatest tie_break wins a same-date tie. Mean uses observed values per
        quantitative field and adds its count and first/last contributing dates.
        """
        assembly = {
            "operation": "assemble",
            "sources": self.report.to_dict("records"),
            "adjustments": self.adjustments,
        }
        if all(option is None for option in (rule, fields, baseline, complete, tie_break)):
            ph = Phenotype(self.participants, traits=self.traits, covariates=self.covariates)
            ph.history.append(assembly)
            return ph
        if not isinstance(fields, (list, tuple)) or not fields or len(fields) != len(set(fields)):
            raise InputError("Specify distinct visit fields")
        fields = list(fields)
        allowed = set(self.visits) - set(self.keys) - {"VISIT"}
        if set(fields) - allowed:
            raise InputError(f"Unknown visit fields: {sorted(set(fields) - allowed)}")
        if rule not in ("baseline", "latest_complete", "mean"):
            raise InputError("rule must be baseline, latest_complete or mean")
        if (rule == "baseline") != (baseline is not None):
            raise InputError("Only the baseline rule requires a baseline visit identifier")
        if rule != "latest_complete" and (complete is not None or tie_break is not None):
            raise InputError("complete and tie_break apply to latest_complete")
        if rule == "latest_complete":
            complete = fields if complete is None else complete
            if not isinstance(complete, (list, tuple)) or not complete or set(complete) - allowed:
                raise InputError("Select declared fields for completeness")
            if tie_break is not None and tie_break not in (allowed | {"VISIT"}):
                raise InputError("Unknown tie_break column")
        traits = {f: self.visit_traits[f] for f in fields if f in self.visit_traits}
        covars = {f: self.visit_covariates[f] for f in fields if f in self.visit_covariates}
        if rule == "mean":
            if any({**traits, **covars}.get(f) != "quantitative" for f in fields):
                raise InputError("Means require quantitative visit fields")
            outputs = [f + suffix for f in fields for suffix in ("", "_N", "_FIRST_DATE", "_LAST_DATE")]
            if len(outputs) != len(set(outputs)):
                raise InputError("Visit fields collide with mean audit columns")

        summary = summarize_visits(
            self.visits,
            self.keys,
            self.date,
            fields,
            rule=rule,
            baseline=baseline,
            complete=complete,
            tie_break=tie_break,
        )
        data, _ = add_columns(self.participants, summary, self.keys, rule)
        if rule == "mean":
            for f in fields:
                data[f + "_N"] = data[f + "_N"].fillna(0).astype(int)
        ph = Phenotype(data, traits={**self.traits, **traits}, covariates={**self.covariates, **covars})
        ph.history.append(assembly)
        ph.history.append(
            {
                "operation": "summarize_visits",
                "rule": rule,
                "fields": fields,
                "baseline": baseline,
                "complete": complete,
                "tie_break": tie_break,
            }
        )
        return ph

    def export(self, out):
        """Write both grains, matching counts and all configured phenotype definitions."""
        tables = {"participants": self.participants, "visits": self.visits, "matches": self.report}
        definitions = []
        for name, definition in self.derivations.items():
            if not isinstance(name, str) or not name.isidentifier() or name in (*tables, "definitions"):
                raise InputError(f"Choose a distinct identifier for the output table: {name}")
            try:
                ph = self.to_phenotype(**definition)
            except (TypeError, InputError) as exc:
                raise InputError(f"derivations.{name}: {exc}") from exc
            tables[name] = ph.data
            definitions.append({"TABLE": name, "HISTORY": json.dumps(ph.history, default=str)})
        if definitions:
            tables["definitions"] = pd.DataFrame(definitions)
        return write_sample_tables(tables, out)
