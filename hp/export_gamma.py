#!/usr/bin/env python3
"""gamma with the terms its error is formed from (#1178 section 6b): hp/data/gamma_all.csv, one row per gamma the project has computed,
in the record format of delta_all.csv (hp/err_classes.py).

    cd hp && python3 export_gamma.py                       write data/gamma_all.csv
    cd hp && python3 export_gamma.py --verify [--mutate=terms|missing|gamma|drop]

Rows, from the files that hold them (no raw-data clone is needed):
  lowD   data/delta_dd_lowD.csv, the rows with a gamma: gamma at (D, M), M 48 to 128, D 3.5 to 8.2
  tau    data/gamma_tau_lowD.csv: the tau-mapped gamma at D 3.044375, M' 96, 128, 160
  tilted data/gamma_tilted_lowD.csv: gamma on the tilted states, D 3.011 to 3.043, M 320 and 384 (export_gamma_tilted.py)
  stretched data/gamma_stretched_lowD.csv: gamma on #1302's stretched-grid states, per M' (export_gamma_tilted.py)
  highM  data/gamma_highM_lowD.csv: gamma at D 3.125 to 3.475, M 96 to 320, from #1070's lowD_gamma.py records
         (export_gamma_highM_lowD.py; its state_origin column marks the one state made by a lift)
  dd     data/gamma_dd.jsonl and data/local/gamma_dd.jsonl: gamma(D) from the double-double states, D 8.25 to 61.03, one row per D
         (the local file's where both have it, as check_numbers.py reads them), without the rows that have no gamma
  form_s data/gamma_form_s.csv: gamma at D 250 and up from form S's stored states (export_gamma_form_s.py)

Columns: D, M, gamma (as the source writes it), kind, source (the file and, for dd, the state), err, err_kind, then err_bound,
err_estimator, err_xcheck, err_rule, err_class and err_terms as in data/delta_err_terms.csv: err_terms is
"name:class:value;...;missing:name|name", each name a line of data/err_kinds.csv, err_rule is "sum" (the terms are independent
sources of error, added), err is that sum, err_kind the term's name (or "gamma dM + root" for the two), err_class the weakest
term's class.

The terms:
  gamma dM    |gamma(M) - gamma(next lower M)| at the same D (a cross-check: two resolutions of one problem): lowD rows with a lower M
              at their D, tau and stretched rows with a lower M' (equal to the file's gamma_change_from_lower_Mp), tilted and highM rows with a
              lower M (equal to the file's gamma_change_from_lower_M), and dd rows whose record carries an
              M 48 re-solve (|1/lam48 - 1/lam|, gamma_dd.py --M48)
  gamma root  (xtol + rtol lam) / lam^2, brentq's tolerance on lam carried over to gamma = 1/lam (dd rows; the records do not store
              the tolerance, which is find_lam's default, xtol 1e-14 and rtol 1e-15): an estimator, since it bounds the root of the
              computed det M(lam), whose sign carries the Jacobian's rounding. On a form_s row it is the search's last step,
              |root_step| / lam^2
A row without gamma dM lists "missing:gamma dM" and keeps err empty: the root tolerance alone is not an error bar for gamma. No term
for the node layout is registered: no code forms one (the highM pairs at D 3.35 and 3.4 change the nodes with M).

--verify rebuilds the table from the sources and exits 1 on any difference, and err_classes.py check --table=data/gamma_all.csv
applies C1 to C12 to it. --mutate=terms (the first term of the first row with an err ten times as large), missing (the missing entry
of the first row that has one dropped), gamma (the first row's gamma one part in 1e9 away) and drop (the last row) are the controls:
each must make --verify exit 1.
"""
import csv
import json
import os
import sys

import err_classes

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "data", "gamma_all.csv")
COLS = ["D", "M", "gamma", "kind", "source", "err", "err_kind"] + err_classes.TERM_COLS
XTOL, RTOL = 1e-14, 1e-15       # find_lam's brentq defaults (gamma_dd.py)
BOTH = "gamma dM + root"        # err_kind of a row with both terms: their sum, an estimator since one term is
REGISTRY = err_classes.read(err_classes.REGISTRY)


def change(g, g0):
    """gamma at one resolution minus gamma at the next lower one, as a size"""
    return abs(g - g0)


def root_err(lam):
    """brentq's tolerance on lam (xtol absolute, rtol relative), as an error of gamma = 1/lam"""
    return (XTOL + RTOL * lam) / lam ** 2


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def make(D, M, gamma, kind, source, terms, missing):
    """one row: err is the sum of the terms where nothing is missing that could be larger (gamma dM), empty otherwise"""
    c = err_classes.columns(terms, "sum", REGISTRY, missing=missing) if terms or missing else {k: None for k in err_classes.TERM_COLS}
    row = dict(D=D, M=M, gamma=gamma, kind=kind, source=source, err="", err_kind="")
    cells = {k: ("" if v is None else f"{v:.1e}" if isinstance(v, float) else v) for k, v in c.items()}
    if terms and "gamma dM" not in missing:
        row["err"] = f"{sum(terms.values()):.1e}"
        row["err_kind"] = next(iter(terms)) if len(terms) == 1 else BOTH
    row.update(cells)
    return row


def lowd_rows():
    rows = [r for r in err_classes.read(os.path.join(HERE, "data", "delta_dd_lowD.csv")) if num(r["gamma"]) is not None]
    out = []
    for r in rows:
        lower = [int(x["M"]) for x in rows if x["D"] == r["D"] and int(x["M"]) < int(r["M"])]
        terms, missing = {}, ["gamma dM"]
        if lower:
            g0 = num(next(x["gamma"] for x in rows if x["D"] == r["D"] and int(x["M"]) == max(lower)))
            terms, missing = {"gamma dM": change(num(r["gamma"]), g0)}, []
        out.append(make(r["D"], r["M"], r["gamma"], "lowD", r["source"], terms, missing))
    return out


def ladder_rows(name, kind, mcol, stored_col, rtol):
    """the rows of a table that stores each gamma's change from the next lower M at its D: gamma dM where a lower M
    exists, checked against the stored change to rtol"""
    rows = err_classes.read(os.path.join(HERE, "data", name))
    out = []
    for r in rows:
        lower = [int(x[mcol]) for x in rows if x["D"] == r["D"] and int(x[mcol]) < int(r[mcol])]
        terms, missing = {}, ["gamma dM"]
        if lower:
            g0 = num(next(x["gamma"] for x in rows if x["D"] == r["D"] and int(x[mcol]) == max(lower)))
            terms, missing = {"gamma dM": change(num(r["gamma"]), g0)}, []
            stored = num(r[stored_col])
            if stored is None or abs(abs(stored) - terms["gamma dM"]) > rtol * terms["gamma dM"]:
                sys.exit(f"{name} D {r['D']} {mcol} {r[mcol]}: change {terms['gamma dM']:.6e}, the file's {stored}")
        out.append(make(r["D"], r[mcol], r["gamma"], kind, r["source"], terms, missing))
    return out


def tau_rows():
    return ladder_rows("gamma_tau_lowD.csv", "tau", "Mp", "gamma_change_from_lower_Mp", 1e-9)


def tilted_rows():
    # the file's change is the decimal difference; this one is of doubles, off by up to 1e-17 of 1e-10
    return ladder_rows("gamma_tilted_lowD.csv", "tilted", "M", "gamma_change_from_lower_M", 1e-6)


def stretched_rows():
    return ladder_rows("gamma_stretched_lowD.csv", "stretched", "Mp", "gamma_change_from_lower_Mp", 1e-6)


def highm_rows():
    # the file's change is the same doubles' difference, which is exact
    return ladder_rows("gamma_highM_lowD.csv", "highM", "M", "gamma_change_from_lower_M", 1e-9)


def dd_rows():
    by = {}
    for fn in ("data/gamma_dd.jsonl", "data/local/gamma_dd.jsonl"):
        for line in open(os.path.join(HERE, fn)):
            r = json.loads(line) if line.strip() else None
            if r and r.get("gamma"):
                by[round(r["D"], 6)] = (fn, r)
    out = []
    for k in sorted(by):
        fn, r = by[k]
        terms, missing = {"gamma root": root_err(r["lam"])}, ["gamma dM"]
        if r.get("M48") and r["M48"].get("lam"):
            terms["gamma dM"] = change(1 / r["M48"]["lam"], 1 / r["lam"])
            missing = []
        out.append(make(repr(r["D"]), str(r["M"]), repr(r["gamma"]), "dd", f"hp/{fn}:{r['state']}", terms, missing))
    return out


def form_s_rows():
    return [make(r["D"], r["M"], r["gamma"], "form_s", r["source"], {"gamma root": abs(float(r["root_step"])) / float(r["lam"]) ** 2},
                 ["gamma dM"]) for r in err_classes.read(os.path.join(HERE, "data", "gamma_form_s.csv"))]


def build():
    return lowd_rows() + highm_rows() + tau_rows() + tilted_rows() + stretched_rows() + dd_rows() + form_s_rows()


def verify(mutate=""):
    have = err_classes.read(OUT)
    want = build()
    if mutate == "drop":
        have = have[:-1]
    elif mutate == "gamma":
        have[0]["gamma"] = repr(float(have[0]["gamma"]) * (1 + 1e-9))
    elif mutate == "terms":
        r = next(r for r in have if r["err"])
        name, cls, v = r["err_terms"].split(";")[0].rsplit(":", 2)
        r["err_terms"] = r["err_terms"].replace(f"{name}:{cls}:{v}", f"{name}:{cls}:{float(v) * 10:.1e}", 1)
    elif mutate == "missing":
        r = next(r for r in have if ";missing:" in r["err_terms"] or r["err_terms"].startswith("missing:"))
        r["err_terms"] = r["err_terms"].partition(";missing:")[0] if ";missing:" in r["err_terms"] else ""
    elif mutate:
        sys.exit(f"unknown --mutate={mutate}")
    bad = 0
    if len(have) != len(want):
        bad += 1
        print(f"DIFFERS: {len(have)} rows against {len(want)} from the sources")
    for h, w in zip(have, want):
        if any(h[c] != w[c] for c in COLS):
            bad += 1
            print(f"DIFFERS: {w['kind']} D {w['D']} M {w['M']}: " + "; ".join(f"{c} {h[c]!r} against {w[c]!r}" for c in COLS if h[c] != w[c])[:300])
    n = {k: sum(r["kind"] == k for r in want) for k in ("lowD", "highM", "tau", "tilted", "stretched", "dd", "form_s")}
    print(f"verify: {len(want)} rows ({', '.join(f'{k} {v}' for k, v in n.items())}), {sum(bool(r['err']) for r in want)} with an err, "
          f"{bad} differences" + (f" (mutate={mutate})" if mutate else ""))
    return bad == 0


def main():
    opts = dict((a[2:] + "=").split("=")[:2] for a in sys.argv[1:] if a.startswith("--"))
    if "verify" in opts or "mutate" in opts:
        return 0 if verify(opts.get("mutate", "")) else 1
    rows = build()
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS)
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} rows -> {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
