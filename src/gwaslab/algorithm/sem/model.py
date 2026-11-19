"""Structural equation model syntax and parameter table, following ``lavaan`` (0.6-19).

Parses the subset of lavaan model syntax that Genomic SEM uses on a covariance matrix and
builds the parameter table that ``lavaan::sem()`` builds from it, row for row:

- operators ``=~`` (loadings), ``~`` (regressions), ``~~`` (variances and covariances),
  ``:=`` (defined parameters), ``==`` between labels or a label and a number, and ``<`` /
  ``>`` bounds between a label and a number;
- modifiers ``NA*x`` (free), ``0.5*x`` (fixed), ``lbl*x`` (label; a label shared by several
  rows makes them one parameter) and ``start(0.5)*x`` (start value);
- several formulas per line with ``;``, formulas continued over lines, ``#`` and ``!``
  comments, several left-hand variables (``y1 + y2 ~ x``).

Defaults of ``sem()`` applied to the user rows (``lav_partable_flat``): residual variances of
the observed variables in data order, variances of all latent variables, covariances among
exogenous latent variables and among the purely dependent variables, the (co)variances of
the observed predictors (free, as lavaan has them with DWLS), the first loading of each
factor fixed to 1 (``auto.fix.first``) unless ``std_lv``, and the residual variance of a
single indicator fixed to 0 (``auto.fix.single``).

References
----------
Rosseel Y (2012). lavaan: an R package for structural equation modeling. J Stat Softw 48(2).
lavaan 0.6-19, https://lavaan.ugent.be, GPL (>= 2). Rewritten from the documented behaviour
and the parameter tables lavaan produces; no lavaan code is copied.
"""
from __future__ import annotations

import ast
import itertools
import math
import re
from dataclasses import dataclass, field

_OPERATORS = (":=", "=~", "~~", "==", "<~", "~", "<", ">")
_NAME = re.compile(r"^[A-Za-z_.][A-Za-z0-9_.]*$")


class ModelSyntaxError(ValueError):
    """The model text is not valid (supported) lavaan syntax."""


@dataclass
class Row:
    """One parameter: ``lhs op rhs`` with its status."""

    lhs: str
    op: str
    rhs: str
    user: bool
    free: bool = True
    value: float = math.nan  # fixed value, or start value of a free parameter
    label: str = ""
    index: int = -1  # position of the parameter in the free vector (-1: fixed)
    na: bool = False  # freed explicitly with NA*


@dataclass
class ParTable:
    """Parameter table of a model (no defined parameters)."""

    rows: list[Row]
    ov: list[str]  # observed variables, data order
    lv: list[str]  # latent variables, order of definition
    defined: list[tuple[str, str]] = field(default_factory=list)  # (name, expression)
    bounds: dict[str, tuple[float, float]] = field(default_factory=dict)  # label -> (low, high)
    n_free: int = 0

    def free_rows(self) -> list[Row]:
        return [r for r in self.rows if r.free]

    def labels(self) -> dict[str, int]:
        """Label -> index in the free vector, for the free labelled parameters."""
        return {r.label: r.index for r in self.rows if r.free and r.label}


@dataclass
class _Statement:
    lhs: list[str]
    op: str
    terms: list[tuple[str, list[str]]]  # (variable, modifiers)
    raw_rhs: str


def _strip_comments(text: str) -> list[str]:
    out = []
    for line in text.replace("\r", "\n").split("\n"):
        line = re.split(r"[#!]", line, maxsplit=1)[0]
        out.extend(part.strip() for part in line.split(";"))
    return [s for s in out if s]


def _find_operator(s: str) -> tuple[str, int] | None:
    for op in _OPERATORS:
        pos = s.find(op)
        if pos >= 0:
            return op, pos
    return None


def _join_lines(lines: list[str]) -> list[str]:
    # a formula may continue on the next line: join lines that have no operator, and lines
    # following one that ends with "+" or "*"
    out: list[str] = []
    for line in lines:
        if out and (_find_operator(line) is None or out[-1].endswith(("+", "*")) or line.startswith("+")):
            out[-1] = out[-1] + line
        else:
            out.append(line)
    return out


def _split_terms(rhs: str) -> list[tuple[str, list[str]]]:
    terms = []
    for term in rhs.split("+"):
        term = term.strip()
        if not term:
            raise ModelSyntaxError(f"empty term in {rhs!r}")
        parts = [p.strip() for p in term.split("*")]
        var, mods = parts[-1], parts[:-1]
        if not _NAME.match(var):
            raise ModelSyntaxError(f"{var!r} is not a variable name (in {rhs!r})")
        terms.append((var, mods))
    return terms


def _parse(text: str) -> list[_Statement]:
    """Split model text into statements (one per formula)."""
    statements = []
    for line in _join_lines(_strip_comments(text)):
        found = _find_operator(line)
        if found is None:
            raise ModelSyntaxError(f"no operator in {line!r}")
        op, pos = found
        if op == "<~":
            raise ModelSyntaxError("formative indicators (<~) are not supported")
        lhs_text, rhs_text = line[:pos].strip(), line[pos + len(op):].strip()
        if op in (":=", "==", "<", ">"):
            statements.append(_Statement([lhs_text.replace(" ", "")], op, [], rhs_text.replace(" ", "")))
            continue
        if op == "~" and rhs_text in ("1", "0"):
            raise ModelSyntaxError("intercepts (~ 1) are not part of a covariance model")
        lhs = [v.strip() for v in lhs_text.split("+")]
        for v in lhs:
            if not _NAME.match(v):
                raise ModelSyntaxError(f"{v!r} is not a variable name (in {line!r})")
        statements.append(_Statement(lhs, op, _split_terms(rhs_text), rhs_text))
    return statements


def _number(s: str) -> float | None:
    try:
        return float(s)
    except ValueError:
        return None


def _apply_modifiers(row: Row, mods: list[str]) -> None:
    for mod in mods:
        m = re.fullmatch(r"start\((.+)\)", mod)
        if mod == "NA":
            row.free, row.value, row.na = True, math.nan, True
        elif m:
            v = _number(m.group(1))
            if v is None:
                raise ModelSyntaxError(f"start value {mod!r} is not a number")
            row.free, row.value = True, v
        elif _number(mod) is not None:
            row.free, row.value = False, float(mod)
        elif _NAME.match(mod):
            row.label = mod
        else:
            raise ModelSyntaxError(f"modifier {mod!r} is not supported")


def build(text: str, observed: list[str], *, std_lv: bool = False) -> ParTable:
    """Build the lavaan ``sem()`` parameter table of a model.

Parameters
----------
text : str
    Model in lavaan syntax.
observed : list of str
    Names of the observed variables (columns of S) in data order; the model may use a subset.
std_lv : bool
    Fix latent variances to 1 instead of the first loadings.

Returns
-------
ParTable
    User rows in model order, then the default rows; free parameters numbered with shared
    labels (and ``==`` between labels) counted once.
"""
    statements = _parse(text)
    formulas = [s for s in statements if s.op in ("=~", "~", "~~")]
    if not formulas:
        raise ModelSyntaxError("the model has no =~, ~ or ~~ formula")
    lv: list[str] = []
    for s in formulas:
        if s.op == "=~":
            for v in s.lhs:
                if v not in lv:
                    lv.append(v)
    appearance: list[str] = []
    for s in formulas:
        for v in s.lhs + [t[0] for t in s.terms]:
            if v not in appearance:
                appearance.append(v)
    unknown = [v for v in appearance if v not in lv and v not in observed]
    if unknown:
        raise ModelSyntaxError(f"variable(s) {unknown} are neither latent (no =~) nor in the data ({observed})")
    ov_used = {v for v in appearance if v not in lv}
    ov = [v for v in observed if v in ov_used]
    rank = {v: i for i, v in enumerate(appearance)}

    user: list[Row] = []
    seen: dict[tuple[str, str, str], Row] = {}
    for s in formulas:
        for lhs in s.lhs:
            for var, mods in s.terms:
                if s.op == "~~" and lhs != var and rank[lhs] > rank[var]:
                    a, b = var, lhs  # lavaan orders a covariance by first appearance
                else:
                    a, b = lhs, var
                key = (a, s.op, b)
                row = seen.get(key)
                if row is None:
                    row = Row(a, s.op, b, user=True)
                    seen[key] = row
                    user.append(row)
                _apply_modifiers(row, mods)
    if any(r.op == "=~" and r.rhs == r.lhs for r in user):
        raise ModelSyntaxError("a latent variable cannot be its own indicator")

    # variable types (lav_partable_vnames)
    eqs_y = _unique(r.lhs for r in user if r.op == "~")
    eqs_x = _unique(r.rhs for r in user if r.op == "~")
    v_ind = _unique(r.rhs for r in user if r.op == "=~")
    ov_ind = [v for v in v_ind if v not in lv]
    ov_y_all = [v for v in eqs_y if v not in lv and v not in ov_ind]
    ov_x = [v for v in eqs_x if v not in lv and v not in ov_ind and v not in ov_y_all]
    in_user_cov = {r.lhs for r in user if r.op == "~~"} | {r.rhs for r in user if r.op == "~~"}
    ov_x = [v for v in ov if v in ov_x and v not in in_user_cov]  # data order
    ov_nox = [v for v in ov if v not in ov_x]
    lv_x = [v for v in lv if v not in v_ind and v not in eqs_y]
    ov_y = [v for v in ov if v in eqs_y and v not in v_ind and v not in eqs_x and v not in lv]
    lv_y = [v for v in lv if v in eqs_y and v not in v_ind and v not in eqs_x]

    default: list[tuple[str, str]] = [(v, v) for v in ov_nox] + [(v, v) for v in lv]
    default += list(itertools.combinations(lv_x, 2))
    default += list(itertools.combinations(lv_y + ov_y, 2))
    default += [(a, b) for i, a in enumerate(ov_x) for b in ov_x[i:]]
    taken = {(r.lhs, r.op, r.rhs) for r in user} | {(r.rhs, r.op, r.lhs) for r in user}
    rows = list(user) + [Row(a, "~~", b, user=False) for a, b in default if (a, "~~", b) not in taken]

    if std_lv:
        for r in rows:
            if r.op == "~~" and r.lhs == r.rhs and r.lhs in lv:
                r.free, r.value = False, 1.0
    else:
        done: set[str] = set()
        for r in rows:  # first loading of each factor, unless the user freed or fixed it
            if r.op == "=~" and r.lhs not in done:
                done.add(r.lhs)
                if r.free and not r.na:
                    r.free, r.value = False, 1.0
    counts = {f: sum(1 for r in user if r.op == "=~" and r.lhs == f) for f in lv}
    single = [r.rhs for r in user if r.op == "=~" and counts[r.lhs] == 1 and r.rhs not in lv
              and sum(1 for q in user if q.op == "=~" and q.rhs == r.rhs) == 1]
    for r in rows:
        if not r.user and r.op == "~~" and r.lhs == r.rhs and r.lhs in single:
            r.free, r.value = False, 0.0

    table = ParTable(rows=rows, ov=ov, lv=lv)
    _constraints(table, statements)
    renumber(table)
    return table


def _unique(values) -> list[str]:
    out: list[str] = []
    for v in values:
        if v not in out:
            out.append(v)
    return out


def _constraints(table: ParTable, statements: list[_Statement]) -> None:
    by_label: dict[str, list[Row]] = {}
    for r in table.rows:
        if r.label:
            by_label.setdefault(r.label, []).append(r)
    for s in statements:
        if s.op == ":=":
            name = s.lhs[0]
            if not _NAME.match(name):
                raise ModelSyntaxError(f"defined parameter name {name!r} is not valid")
            table.defined.append((name, s.raw_rhs))
        elif s.op == "==":
            a, b = s.lhs[0], s.raw_rhs
            if a in by_label and b in by_label:
                rows = by_label.pop(b)
                for r in rows:
                    r.label = a
                by_label[a].extend(rows)
            elif a in by_label and _number(b) is not None:
                for r in by_label[a]:
                    r.free, r.value = False, float(b)
            elif b in by_label and _number(a) is not None:
                for r in by_label[b]:
                    r.free, r.value = False, float(a)
            else:
                raise ModelSyntaxError(f"constraint '{a} == {b}' needs labels used in the model")
        elif s.op in ("<", ">"):
            a, b = s.lhs[0], s.raw_rhs
            if a in by_label and _number(b) is not None:
                label, value, upper = a, float(b), s.op == "<"
            elif b in by_label and _number(a) is not None:
                label, value, upper = b, float(a), s.op == ">"
            else:
                raise ModelSyntaxError(f"bound '{a} {s.op} {b}' needs a label used in the model and a number")
            low, high = table.bounds.get(label, (-math.inf, math.inf))
            table.bounds[label] = (low, value) if upper else (value, high)
    # a label shared by a fixed row fixes all of its rows (as lavaan's equality does)
    for label, rows in by_label.items():
        fixed = [r for r in rows if not r.free]
        if fixed:
            for r in rows:
                r.free, r.value = False, fixed[0].value
    for label in table.bounds:
        if label not in by_label or not any(r.free for r in by_label[label]):
            raise ModelSyntaxError(f"bound on {label!r}, which is not a free labelled parameter")


def renumber(table: ParTable) -> None:
    """Number the free parameters in row order; a shared label is one parameter.

Parameters
----------
table : ParTable
    Table whose rows' ``free`` flags changed (renumbered in place).
"""
    index: dict[str, int] = {}
    n = 0
    for r in table.rows:
        if not r.free:
            r.index = -1
            continue
        if r.label and r.label in index:
            r.index = index[r.label]
            continue
        r.index = n
        if r.label:
            index[r.label] = n
        n += 1
    table.n_free = n


# ---------------------------------------------------------------------------- defined parameters

_FUNCS = {"sqrt", "exp", "log", "abs"}


def compile_defined(table: ParTable):
    """Compile the ``:=`` parameters into a function of the free vector.

Parameters
----------
table : ParTable
    Parameter table with its defined parameters.

Returns
-------
callable
    ``f(theta) -> list`` of the defined values in order; works with complex ``theta`` (for
    complex-step derivatives). Expressions may use labels, earlier defined names, numbers,
    ``+ - * / ^ **`` and ``sqrt exp log abs``.
"""
    labels = table.labels()
    fixed_labels = {r.label: r.value for r in table.rows if r.label and not r.free}
    trees = []
    known = set(labels) | set(fixed_labels)
    for name, expr in table.defined:
        tree = ast.parse(expr.replace("^", "**"), mode="eval")
        for node in ast.walk(tree):
            if isinstance(node, ast.Name) and node.id not in known and node.id not in _FUNCS:
                raise ModelSyntaxError(f"{name} := {expr}: {node.id!r} is not a label of the model")
            if not isinstance(node, (ast.Expression, ast.BinOp, ast.UnaryOp, ast.Constant, ast.Name,
                                     ast.Call, ast.Load, ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow,
                                     ast.USub, ast.UAdd)):
                raise ModelSyntaxError(f"{name} := {expr}: {type(node).__name__} is not supported")
            if isinstance(node, ast.Call) and not (isinstance(node.func, ast.Name) and node.func.id in _FUNCS):
                raise ModelSyntaxError(f"{name} := {expr}: only sqrt, exp, log and abs can be called")
        trees.append((name, tree.body))
        known.add(name)

    def _evaluate(theta):
        env = {k: theta[i] for k, i in labels.items()}
        env.update(fixed_labels)
        values = []
        for name, node in trees:
            env[name] = _eval(node, env)
            values.append(env[name])
        return values

    return _evaluate


def _eval(node, env):
    import numpy as np

    if isinstance(node, ast.Constant):
        return float(node.value)
    if isinstance(node, ast.Name):
        return env[node.id]
    if isinstance(node, ast.UnaryOp):
        v = _eval(node.operand, env)
        return -v if isinstance(node.op, ast.USub) else v
    if isinstance(node, ast.BinOp):
        a, b = _eval(node.left, env), _eval(node.right, env)
        op = node.op
        if isinstance(op, ast.Add):
            return a + b
        if isinstance(op, ast.Sub):
            return a - b
        if isinstance(op, ast.Mult):
            return a * b
        if isinstance(op, ast.Div):
            return a / b
        return a ** b
    fn, arg = node.func.id, _eval(node.args[0], env)
    if fn == "abs":  # complex-step safe, elementwise
        return np.where(np.real(arg) >= 0, arg, -arg)
    return {"sqrt": np.sqrt, "exp": np.exp, "log": np.log}[fn](arg)
