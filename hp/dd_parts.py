#!/usr/bin/env python3
"""Stored parts of a Delta, read as the doubles they name (#1165, notes/DD_PARTS.md).

hp/data/delta_all.csv, delta_qd.csv and delta_series.csv store each part (Delta_q0..3, Delta_hi, Delta_lo) as repr() of
an f64. Taking the text itself as the number, at 40 or 60 digits, reads a decimal that differs from the double by up to
half an ulp (1.1e-16 for a first part near 1.7). part() and total() read the double. A JSON number is a double already, so a
json.loads record's Delta_hi is exact as it is; a "Delta" string written by mp.nstr is a decimal built to be read as one.
Neither needs this.

    python3 dd_parts.py check [--mutate=NAME] [--root=DIR]           exit 1 on any failure
    python3 dd_parts.py audit [RAW]                                  every site of #1165, what it reads, the size of the text reading

D_exact(row, kind=None) is a row's D read the way its solve read it (AGENTS.md "Stored D"): a Fraction. Direct,
ladder_fit, chain_fit and series rows: the decimal of the D string. dd rows: round(D, 6) as a double. qd, kf21 and
pinned rows: the double float(D). Another kind raises. D_mp(row, kind=None) is the same number as an mpf at the current
precision.

check:
  (D) planted rows with a known exact D per kind, written from the D string by hand, not by D_exact; an unknown kind
      must raise.
  (P) planted rows with a known exact sum: total() must equal it and the text reading must miss it by 1e-17 or more.
  (S) S1: no tracked .py outside JSON_SITES passes a CSV part's text to mpf (OLD) or lists the parts' raw text with
      row.get (OLD_LIST). S2: every file in FIXED imports this module; INLINE files convert with float() on the line.
      S3 to S5: no file outside D_SITES opens a Delta table and converts a row's D raw, no entry of D_SITES is stale,
      and every file of D_FIXED reads D through D_exact, D_mp or arb_D.
--mutate: text makes (P) read the text; d_decimal, d_dd, d_double and d_unknown make one branch of D_exact wrong, and
(D) must fail; source, fit_source and fit_new plant a raw reading, and S1, S5 and S3 must fail. Each exits 1.
--root=DIR scans another tree, for example an export of the commit before the fix.
"""
import csv
import json
import math
import os
import random
import re
import subprocess
import sys
from decimal import Decimal
from fractions import Fraction

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
QD = tuple(f"Delta_q{i}" for i in range(4))
DD = QD[:2]


def part(text):
    """The double that a stored part's text names, exactly, as an mpf; an empty part is 0."""
    return mp.mpf(0) if text in ("", None) else mp.mpf(float(text))


def total(row, names=QD):
    """Sum of the row's parts, rounded once to the caller's precision (exact in 110 bits for two parts of a Delta near 1.7)."""
    return mp.fsum(part(row[n]) for n in names)


def text_total(row, names=QD):
    """The reading this module replaces: the parts' decimal text taken as exact numbers. Kept for the controls and the audit."""
    return mp.fsum(mp.mpf(row[n]) for n in names if row[n] not in ("", None))


# files that read a part as a double through this module (the 13 files of #1165 that read CSV text)
FIXED = ["hp/track_c.py", "hp/track_c_fold.py", "hp/chain_vs_series.py", "hp/qd_remainder.py", "hp/form_s.py",
         "hp/jump.py", "check_numbers.py", "make_all_values.py"]
INLINE = ["solver/basics/eeg_gap.py"]       # converts the parts with float() on the line (its D comes from D_mp)
# files that read Delta_hi / Delta_lo from json.loads records, which are doubles (types checked by `audit`)
JSON_SITES = {
    "hp/chain_dM.py": "gamma_dd.py record: Delta, Delta_lo are float() values",
    "hp/dd_fits_mp.py": "load_points(scan=): scan_hp.py writes float() values",
    "hp/large_d_extrap.py": "scan_hp.py records: float() values",
    "hp/lowD_highM_report.py": "lowD_highM.py records: float() values",
    "matter/sigma_ms/chain_table.py": "run_eta.py: Delta_hi, Delta_lo are float(); qd.Delta is mp.nstr(.., 60), a decimal built to be read",
    "matter/sigma_ms/fit_min.py": "run_eta.py records: Delta_hi, Delta_lo are float()",
    "matter/sigma_ms/tables.py": "run_eta.py records: Delta_hi, Delta_lo are float()",
}
OLD = re.compile(r"mpf\(\s*\w+\[\s*f?[\"'](Delta_q(\d|%d|\{)|Delta_hi|Delta_lo)")
# a list of the parts' raw text built with row.get, which a later mpf(text) reads (make_all_values.py before #1177's fix)
OLD_LIST = re.compile(r"\[\s*\w+\.get\(\s*f?[\"']Delta_q(\d|%d|\{)")
SKIP = {".git", "lean", "target", "node_modules", "__pycache__", ".venv", "venv"}


def py_files(root):
    # tracked files only: agents' worktrees under .claude/ hold old copies of the readers
    r = subprocess.run(["git", "-C", root, "ls-files", "-z", "--", "*.py"], capture_output=True, text=True)
    if r.returncode == 0:
        yield from (f for f in r.stdout.split("\0") if f)
        return
    for d, ds, fs in os.walk(root):
        ds[:] = [x for x in ds if x not in SKIP]
        for f in fs:
            if f.endswith(".py"):
                yield os.path.relpath(os.path.join(d, f), root)


def source_hits(root, mutate=None):
    """[(file, line no, line)] of the old reading outside JSON_SITES, and the FIXED files that do not import dd_parts."""
    hits, no_import = [], []
    for rel in py_files(root):
        rel = rel.replace(os.sep, "/")
        if rel in JSON_SITES:
            continue
        text = open(os.path.join(root, rel), encoding="utf-8", errors="replace").read()
        if mutate == "source" and rel == FIXED[0]:
            text += '\nv = mp.mpf(r["Delta_' + 'q0"])\n'      # the old reading, split so that this line does not match
        for n, line in enumerate(text.splitlines(), 1):
            if OLD.search(line) or OLD_LIST.search(line):
                hits.append((rel, n, line.strip()))
    for rel, needle in [(f, "dd_parts") for f in FIXED] + [(f, "mpf(float(") for f in INLINE]:
        p = os.path.join(root, rel)
        if not os.path.exists(p) or needle not in open(p, encoding="utf-8").read():
            no_import.append(rel)
    return hits, no_import


# ------------------------------------------------------------------------------------------------------ the row's D
# The kinds of delta_all.csv, delta_replaced.csv and the tables without a kind column (pass kind=: "qd" for delta_qd.csv, "series" for
# delta_series.csv), by how the solve behind a row read its D (AGENTS.md "Stored D", #1224).
def _decimal(s):
    d = Decimal(s.strip())
    if not d.is_finite():
        raise ValueError(f"D {s!r} is not a finite decimal")
    return Fraction(d)


def _finite(s):
    x = float(s)
    if not math.isfinite(x):
        raise ValueError(f"D {s!r} is not finite")
    return x


def _double(s):
    return Fraction(_finite(s))


def _dd(s):
    return Fraction(round(_finite(s), 6))


READERS = {
    "direct": _decimal, "ladder_fit": _decimal, "chain_fit": _decimal, "chain": _decimal,
    "series": _decimal,                    # the series' abscissa: the decimal it was evaluated at
    "ladder": _decimal,                    # sing_data.py's points from a ladder record: its D_str
    "dd": _dd,                             # scan_hp.py: round(D, 6) as a double
    "qd": _double, "kf21": _double,        # solved at float(D)
    "pinned": _double,                     # untested (AGENTS.md); read as anm_run.py reads a state without D_str: the double
}


def D_exact(row, kind=None, readers=None):
    """The D a row's solve used, as an exact Fraction. kind: the row's "kind" column unless given. An unknown kind raises."""
    k = kind if kind is not None else row.get("kind")
    rd = (READERS if readers is None else readers).get(k)
    if rd is None:
        raise ValueError(f"D_exact: unknown row kind {k!r}; known: {sorted(READERS)}")
    return rd(row["D"])


def D_mp(row, kind=None):
    """D_exact as an mpf at the current precision"""
    f = D_exact(row, kind)
    return mp.mpf(f.numerator) / f.denominator


def _planted_D():
    """[(kind, D string, exact D)]: the exact value is written from the string by integer arithmetic or float.as_integer_ratio,
    not through D_exact. Strings chosen so that the decimal, the double and round(D, 6) of a dd row all differ."""
    def dec(s):
        a, _, b = s.partition(".")
        return Fraction(int(a + b), 10 ** len(b))

    def dbl(s):
        n, d = float(s).as_integer_ratio()
        return Fraction(n, d)

    out = []
    for s in ("74.0", "253.06821491606533", "2828.4271247461903", "255.00000000000013", "100000.0", "239.0312345678"):
        out += [(k, s, dec(s)) for k in ("direct", "ladder_fit", "chain_fit", "series", "ladder")]
    for s in ("67.742203", "67.8", "73.265722", "70.123456789"):
        out += [(k, s, dbl(s)) for k in ("qd", "kf21", "pinned")]
    for s in ("3.04315", "12.3456789", "250.0000004", "8.250001"):
        out.append(("dd", s, dbl(str(round(float(s), 6)))))
    return out


def _wrong(mutate):
    """READERS with one branch made wrong: the reading the check exists to catch"""
    r = dict(READERS)
    if mutate == "d_decimal":
        r.update({k: _double for k in ("direct", "ladder_fit", "chain_fit", "chain", "series", "ladder")})
    elif mutate == "d_dd":
        r["dd"] = _double
    elif mutate == "d_double":
        r.update({k: _decimal for k in ("qd", "kf21", "pinned")})
    elif mutate == "d_unknown":
        class Guess(dict):
            def get(self, k, d=None):
                return super().get(k, _decimal)
        return Guess(r)
    return r


def check_D(mutate=None):
    """[(label, ok, detail)] for D_exact"""
    rd = _wrong(mutate)
    pl = _planted_D()
    bad = [(k, s) for k, s, w in pl if D_exact({"D": s, "kind": k}, readers=rd) != w]
    out = [("D1 every planted D is read as its kind's solve read it", not bad, f"{len(bad)} of {len(pl)} differ: {bad[:4]}")]
    # the kind column and the kind argument agree, and kind= wins
    r = {"D": "67.8", "kind": "direct"}
    out.append(("D2 kind= overrides the row's column", D_exact(r, "qd", rd) == Fraction(float("67.8")) and D_exact(r, readers=rd) == Fraction(678, 10),
                f"{D_exact(r, 'qd', rd)} {D_exact(r, readers=rd)}"))
    # controls: the three readings differ on the planted strings, so a branch read as another would be seen by D1
    far = {k: max(abs(w - Fraction(float(s))) for kk, s, w in pl if kk == k) for k in ("direct", "qd")}
    out.append(("D3 control: the decimal and the double differ by 1e-15 or more on the planted decimal rows",
                far["direct"] >= Fraction(1, 10 ** 15), f"{float(far['direct']):.2e}"))
    ddd = [abs(w - Fraction(float(s))) for k, s, w in pl if k == "dd"]
    out.append(("D4 control: round(D, 6) differs from the double on a dd string with more than 6 decimals", max(ddd) > 0, f"{float(max(ddd)):.2e}"))
    # an unknown kind or a missing one raises; so does a D that is not finite
    unk = []
    for k in ("chain_fitx", "", None, "DIRECT", "kf", "tilted"):
        try:
            D_exact({"D": "74.0", "kind": k}, readers=rd)
            unk.append(k)
        except ValueError:
            pass
    try:
        D_exact({"D": "inf"}, kind="series", readers=rd)
        unk.append("D inf")
    except ValueError:
        pass
    out.append(("D5 an unknown or missing kind, and a D that is not finite, raise", not unk, f"read without raising: {unk}"))
    return out


# ---------------------------------------------------------------------------------------- the row's D in the sources
# A file that opens a Delta table (delta_all, delta_qd, delta_series, delta_replaced) and turns a row's D into a number with a raw
# float(r["D"]), mp.mpf(r["D"]), arb(..), Fraction(..) or Decimal(..) reads the double or the decimal of every row, whatever its
# solve read (D_exact). The conversion is allowed only in a file named below with the reason it is right; a file that fits or
# differences rows takes D_exact, D_mp or arb_D instead. Pattern searches, not proofs: a D converted another way is not seen.
D_FIXED = ["solver/quadform/algfit.py", "solver/quadform/cut_compare.py", "solver/basics/eeg_gap.py", "hp/compare_published.py",
           "hp/i1107/negn_poscheck.py", "hp/sing_core.py", "hp/sing_noise.py"]       # each uses D_exact, D_mp or arb_D, and no raw D
D_SITES = {
    "check_numbers.py": "range cuts, string keys, counts, and checks of 1e-12 or coarser; the one formula-minus-Delta check reads dd rows",
    "hp/chain_front.py": "the highest chain_fit D, returned with its state's name",
    "hp/chain_vs_series.py": "qd rows (delta_qd.csv): the double is D_exact; the series fits are delta_dd.csv's",
    "hp/compare_gamma_published.py": "dictionary key to match a published D",
    "hp/dd_parts.py": "in_series and audit: range cuts; defines D_exact",
    "hp/err_classes.py": "smallest and largest D of an err class, printed",
    "hp/err_scatter.py": "qd and dd rows: doubles, so D_exact is float(D)",
    "hp/export_delta_all.py": "the exporter: keys, range cuts and TOL_D matches; D strings are copied into the table; err extrapolation is float64",
    "hp/export_qd.py": "prints D",
    "hp/form_s.py": "matches a row within 1e-6",
    "hp/formula_cut_score.py": "own reader: the decimal for direct rows, the double for the rest, which is D_exact",
    "hp/formula_refit.py": "dd rows only: D_exact is float(D)",
    "hp/freezing_cut_dd.py": "counts dd rows in a range; the interpolation reads freezing_cut.csv",
    "hp/frontier_audit.py": "keys and range cuts of chain_fit rows; the mpf of D reads its own JSON table of states",
    "hp/gamma_cut_refit.py": "matches delta_all.csv rows to gamma rows by D; its fits read the double, under 0.02 sigma from the decimal",
    "hp/i1087/held_offset.py": "direct rows read at the decimal, which is D_exact",
    "hp/jump.py": "matches a series row within 1e-9",
    "hp/kf21_rows.py": "qd rows: the double is D_exact; keys",
    "hp/ladder_solve.py": "orders its own states by D; its comparison with the table is at 1e-6",
    "hp/ladder_table.py": "sort and match keys, the decimal on both sides; its rows are solutions 2 and up, and D strings are copied",
    "hp/lam_frontier.py": "the D of a raw state's meta (D_str), not of a table row",
    "hp/lam_gauge.py": "the D of a raw state's meta (D_str), not of a table row",
    "hp/plot_methods.py": "a graph and its counts",
    "hp/plot_whole_range.py": "a graph and its labels",
    "hp/plot_all_solutions.py": "a table at 12 digits of D and its graph; Delta is copied as text",
    "hp/plot_big_picture.py": "plotting",
    "hp/plot_conditioning.py": "plotting",
    "hp/plot_error_methods.py": "plotting",
    "hp/plot_ladder.py": "plotting; the ladder's D are integers, and Delta is read as a double for the graph",
    "hp/plot_largeD_times.py": "plotting",
    "hp/plot_solver_limits.py": "plotting",
    "hp/plot_two_solutions.py": "a graph: axis positions, and sqrt(D - 2) as a scale of one curve",
    "hp/qd_remainder.py": "qd rows (delta_qd.csv): the double is D_exact; the series fits are delta_dd.csv's",
    "hp/second_fold.py": "a cubic through rows good to 1e-10, for slopes and a crossing quoted to 1e-5",
    "hp/second_solution_limit.py": "key that matches the two tables' D, whole numbers at the shared ones",
    "hp/third_solution_limit.py": "a string key that matches the tables' D; the fit reads the decimal",
    "hp/taylor_discs.py": "dd rows only: D_exact is float(D)",
    "hp/track_c.py": "own reader (row_key, DX): the decimal for chain_fit rows and the double for dd and qd, which is D_exact (#1229)",
    "hp/trackb2/gate1_eps.py": "direct rows only: the decimal is D_exact",
    "solver/factored_horizon_sympy.py": "float64 interpolation of Delta_q0, which the model uses to 1e-4",
    "solver/factored_s/join2_mp.py": "matches a direct row within 1e-9",
    "solver/harmony/dss_explosions/compare.py": "float64 interpolation, printed to 6 digits",
    "solver/harmony/dss_explosions/hopf_vs_delta.py": "float64 interpolation, printed to 8 digits",
    "solver/inner_conv/large_d_period.py": "test: a row's D as an mpf of its decimal, and as a double below D 74 as AGENTS.md says; range cuts",
    "solver/inner_conv/plot_spacetime.py": "a figure",
    "solver/inner_conv/series_second_tables.py": "float64 table, compared to 1e-10",
    "solver/newmath/vector_waves.py": "the D = 4 row of delta_all.csv, exact as a double; the other D are its own tables'",
    "solver/proof/cone_cert_orbit.py": "the D of its own Jacobian file, for the float64 chord step; the table row is that of D = 4, exact as a double",
    "solver/rt/cone_delta.py": "finds the row at the orbit's D within 1e-9; the comparison is to 1e-7",
    "solver/rt/rt_run.py": "matches a row within 1e-9",
    "solver/rt/rt_values.py": "keys of 12 digits to match a stored D; the D each solve used is its own column, D_solved",
    "video/quest_large_d.py": "video",
}
TABLE_NAME = re.compile(r"""["'](?:[\w/.]*/)?delta_(?:all|qd|series|replaced)\.csv["']""")
RAW_D = re.compile(r"""(?<![\w.])(?:float|(?:mp\.)?mpf|arb|Fraction|Decimal)\(\s*\w+\[\s*f?["']D["']\s*\]\s*\)""")
COMPARES = re.compile(r"^\s*(?:[<>]=?|[!=]=)")                  # float(r["D"]) <= x: a range cut or a match
SELECTS = re.compile(r"(?:round\(|key=lambda[^:]*:\s*(?:abs\()?)\s*$")     # round(float(..), n) and sort or nearest-row keys
USES_D_EXACT = re.compile(r"\b(?:D_exact|D_mp|arb_D)\b")


def raw_D_lines(text):
    """[(line no, line)] where a row's D is converted raw and not only compared, rounded for a key or sorted by"""
    out = []
    for n, line in enumerate(text.splitlines(), 1):
        if line.lstrip().startswith("#"):
            continue
        for m in RAW_D.finditer(line):
            if not COMPARES.match(line[m.end():]) and not SELECTS.search(line[:m.start()]):
                out.append((n, line.strip()))
                break
    return out


def d_source_hits(root, mutate=None):
    """(unlisted, stale, fixed_bad): files that open a table and convert D raw but are not in D_SITES; D_SITES files with no such
    line; D_FIXED files that lack D_exact, D_mp or arb_D, or still convert raw. --mutate=fit_source adds a raw line to a fixed file;
    fit_new adds a file with a table and a raw line, unlisted"""
    unlisted, stale, bad, seen = [], [], [], {}
    texts = {}
    for rel in py_files(root):
        rel = rel.replace(os.sep, "/")
        p = os.path.join(root, rel)
        if os.path.exists(p):
            texts[rel] = open(p, encoding="utf-8", errors="replace").read()
    raw = 'x = mp.mp' + 'f(r["D"])\n'                       # split, so that this line does not match
    if mutate == "fit_source":
        texts[D_FIXED[0]] = texts.get(D_FIXED[0], "") + "\n" + raw
    if mutate == "fit_new":
        texts["hp/_planted_fit.py"] = 'rows = open("data/delta_all.csv")\n' + raw
    for rel, text in texts.items():
        hits = raw_D_lines(text)
        seen[rel] = hits
        if rel in D_FIXED:
            if not USES_D_EXACT.search(text) or hits:
                bad.append(f"{rel}" + (f":{hits[0][0]}" if hits else " (no D_exact)"))
        elif hits and TABLE_NAME.search(text) and rel not in D_SITES:
            unlisted.append(f"{rel}:{hits[0][0]}")
    for rel in D_SITES:
        if rel in texts and not seen[rel]:
            stale.append(rel)
        if rel not in texts:
            stale.append(rel + " (missing)")
    for rel in D_FIXED:
        if rel not in texts:
            bad.append(rel + " (missing)")
    return unlisted, stale, bad


def exact(x):
    man, ex = x.man_exp
    return Fraction(int(man)) * Fraction(2) ** int(ex)


def planted(n=40, seed=1165):
    """n rows of four parts with a known exact sum (Fractions of the doubles); the first row's first part is chosen so that
    its decimal text misses the double by at least 4e-17, which is the 17th digit of a number near 1.7."""
    rng = random.Random(seed)
    rows = []
    for i in range(n):
        while True:
            q0 = 1.5 + rng.random()
            gap = abs(Fraction(repr(q0)) - Fraction(q0))
            if i > 0 or gap >= 4e-17:
                break
        q1 = (rng.random() - 0.5) * 2.2e-16
        q2 = (rng.random() - 0.5) * 2.4e-32
        q3 = (rng.random() - 0.5) * 2.6e-48
        r = {"Delta_q0": repr(q0), "Delta_q1": repr(q1), "Delta_q2": repr(q2) if i % 5 else "", "Delta_q3": repr(q3) if i % 7 else ""}
        want = sum((Fraction(float(r[k])) for k in QD if r[k] != ""), Fraction(0))
        rows.append((r, want))
    return rows


def check(mutate=None, root=ROOT):
    """[(label, ok, detail)]"""
    out = check_D(mutate)
    read = text_total if mutate == "text" else total
    with mp.workdps(80):                          # 4 parts down to 1e-48 and 53 bits more need about 220 bits
        rows = planted()
        bad = sum(exact(read(r)) != w for r, w in rows)
        miss = [abs(exact(text_total(r)) - w) for r, w in rows]
        out.append(("P1 every planted row's sum is exact", bad == 0, f"{bad} of {len(rows)} rows differ from the exact sum"))
        out.append(("P2 control: the text reading misses the first row by 1e-17 or more", miss[0] >= Fraction(1, 10 ** 17),
                    f"first row misses by {float(miss[0]):.2e}, {sum(m >= Fraction(1, 10 ** 17) for m in miss)} of {len(rows)} rows by 1e-17 or more"))
        r0, w0 = rows[0]
        change = abs(exact(read(r0)) - exact(text_total(r0)))
        out.append(("P3 the first row's sum differs from the text reading by 1e-17 or more", change >= Fraction(1, 10 ** 17),
                    f"{float(change):.2e}"))
    hits, no_import = source_hits(root, mutate)
    out.append(("S1 no file outside JSON_SITES reads a part with mp.mpf(text)", not hits,
                f"{len(hits)} lines: " + "; ".join(f"{f}:{n}" for f, n, _ in hits[:6]) + (" ..." if len(hits) > 6 else "")))
    out.append(("S2 every fixed file imports dd_parts or converts with float()", not no_import,
                f"missing in {no_import}" if no_import else f"{len(FIXED) + len(INLINE)} files"))
    unlisted, stale, bad = d_source_hits(root, mutate)
    out.append(("S3 no file outside D_SITES opens a Delta table and converts a row's D raw", not unlisted, "; ".join(unlisted[:6]) or f"{len(D_SITES)} listed"))
    out.append(("S4 every file of D_SITES still converts a row's D raw", not stale, "; ".join(stale[:6]) or "none stale"))
    out.append(("S5 every file of D_FIXED uses D_exact, D_mp or arb_D and converts no D raw", not bad, "; ".join(bad[:6]) or f"{len(D_FIXED)} files"))
    return out


def cmd_check(opts):
    root = os.path.abspath(opts.get("root", ROOT))
    ok = True
    for label, good, detail in check(opts.get("mutate"), root):
        print(f"{'ok  ' if good else 'FAIL'} {label}: {detail}")
        ok &= good
    print("dd_parts check: " + ("PASS" if ok else "FAIL") + (f" (mutation {opts['mutate']})" if opts.get("mutate") else ""))
    return 0 if ok else 1


# ---------------------------------------------------------------------------------------------------------- audit
def rows_of(path):
    with open(os.path.join(ROOT, path)) as f:
        return list(csv.DictReader(l for l in f if not l.startswith("#")))


def size(rows, names, dps):
    """(n, max, rms) of |text reading - double reading| of the rows' sums at dps digits"""
    d = []
    with mp.workdps(dps):
        for r in rows:
            d.append(float(abs(text_total(r, names) - total(r, names))))
    return len(d), max(d, default=0.0), math.sqrt(sum(x * x for x in d) / max(1, len(d)))


def kinds(path):
    """{field: {type name: count}} of the Delta fields of a jsonl file"""
    c = {}
    for ln in open(path):
        if not ln.strip():
            continue
        r = json.loads(ln)
        for k in ("Delta", "Delta_lo", "Delta_hi", "Delta_w", "Delta_w_lo", "Delta_c", "Delta_c_lo"):
            if k in r:
                c.setdefault(k, {}).setdefault(type(r[k]).__name__, 0)
                c[k][type(r[k]).__name__] += 1
        if isinstance(r.get("qd"), dict) and "Delta" in r["qd"]:
            c.setdefault("qd.Delta", {}).setdefault(type(r["qd"]["Delta"]).__name__, 0)
            c["qd.Delta"][type(r["qd"]["Delta"]).__name__] += 1
    return c


SERIES_KINDS = ("dd", "qd", "chain_fit")
SERIES_DD_FROM = 8.25         # the continuation's first D: below it the dd rows are the low-D solver's (err_kind dM), not a fit input


def in_series(r, dmax):
    """True for a row of data/delta_all.csv that track C is fitted on (#801, #1178 E1): the rows of kind dd (from D 8.25), qd and
    chain_fit up to dmax. By the row's kind and D, not by an err_kind string: the qd rows fell out of the input for two weeks when their
    err_kind changed from "starts" to "kernel" """
    D = float(r["D"])
    return D <= dmax and (r["kind"] in ("qd", "chain_fit") or (r["kind"] == "dd" and D >= SERIES_DD_FROM))


def cmd_audit(args):
    raw = args[0] if args else None
    da, dq, ds = rows_of("hp/data/delta_all.csv"), rows_of("hp/data/delta_qd.csv"), rows_of("hp/data/delta_series.csv")
    sel = {
        "track_c.py:70": [r for r in da if in_series(r, 245.64 + 1e-9)],
        "form_s.py:419": da,
        "jump.py:119": [r for r in da if r["kind"] == "series"],
        "eeg_gap.py:47": [r for r in da if r["kind"] == "dd" and 10 <= float(r["D"]) <= 61.1],
        "eeg_gap.py:67": [r for r in da if r["published_ref"] == "EEG2026" and float(r["D"]) >= 62],
    }
    print("CSV sites (parts are repr of an f64): n rows, max and rms of |text reading - double reading| of the sum read")
    print(f"{'site':<22}{'file read':<18}{'digits':>6}{'n':>6}{'max':>11}{'rms':>11}")
    csv_sites = [("track_c.py:70", "delta_all.csv", QD, 60), ("chain_vs_series.py:35", "delta_qd.csv", QD, 60),
                 ("qd_remainder.py:28", "delta_qd.csv", QD, 60), ("form_s.py:419", "delta_all.csv", DD, 40),
                 ("jump.py:119", "delta_all.csv", DD, 40), ("track_c_fold.py:107", "delta_series.csv", DD, 60),
                 ("track_c.py:356", "delta_series.csv", DD, 60), ("eeg_gap.py:47", "delta_all.csv", DD, 60),
                 ("eeg_gap.py:67", "delta_all.csv", DD, 60), ("check_numbers.py:2911", "delta_series.csv", DD, 40),
                 ("check_numbers.py:2980", "delta_series.csv", DD, 40)]
    data = {"delta_all.csv": da, "delta_qd.csv": dq, "delta_series.csv": ds}
    for name, f, names, dps in csv_sites:
        rows = sel.get(name, data[f])
        n, mx, rms = size(rows, names, dps)
        print(f"{name:<22}{f:<18}{dps:>6}{n:>6}{mx:>11.2e}{rms:>11.2e}")
    print("\nJSON sites (json.loads records): the Delta types in the stored files; float is exact under mp.mpf")
    files = ["hp/data/lowD_dd.jsonl", "hp/data/lowD_dd_local.jsonl", "hp/data/lowD_highM/lift_D3.7.jsonl",
             "hp/data/lowD_highM/fallback_test_points.jsonl"]
    if raw:
        files += [os.path.join(raw, f) for f in ("I639-mac/data/sm_records.jsonl", "I639-mac/checks/sm_records.jsonl",
                                                 "I916-mac/out/sm_records.jsonl", "I271-macm3/gamma_dd.jsonl",
                                                 "T12-win/scratch/t12/scan_up14.jsonl", "T13-win/scratch/t13/scan_up22.jsonl")]
    for f in files:
        p = f if os.path.isabs(f) else os.path.join(ROOT, f)
        if os.path.exists(p):
            print(f"  {f}: {kinds(p)}")
        else:
            print(f"  {f}: not found")
    hits, _ = source_hits(ROOT)
    print(f"\nsource scan: {len(hits)} remaining lines read a part with mp.mpf(text) outside JSON_SITES")
    for h in hits:
        print("  %s:%d  %s" % h)
    return 0


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    pos = [a for a in sys.argv[2:] if not a.startswith("--")]
    opt = dict(a[2:].split("=", 1) for a in sys.argv[2:] if a.startswith("--") and "=" in a)
    if cmd == "check":
        sys.exit(cmd_check(opt))
    if cmd == "audit":
        sys.exit(cmd_audit(pos))
    sys.exit(__doc__)
