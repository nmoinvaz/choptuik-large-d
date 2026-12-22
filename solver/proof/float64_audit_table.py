#!/usr/bin/env python3
"""The table of #1175 step 4: one row per quoted number of check_numbers.py, its float64 margin and verdict, from the audit runs (float64_audit.py).

    python3 float64_audit_table.py --items ITEMS.json
        every item (check, label, computed, quoted, unit) of every check of check_numbers.py, to ITEMS.json
    python3 float64_audit_table.py ITEMS.json INVENTORY.json RUNDIR PILOT.json NOT_RUN.json OUT.csv SCRIPTS.csv
        INVENTORY.json   data/float64_audit_inventory.json: each check's kind (S: its numbers come from a stored file of a producing script,
                         C: it recomputes them in process, A: arithmetic) and its producing scripts, resolved by hand (#1175 step 1)
        RUNDIR           the runs of step 3: specs.txt and, per run NAME, NAME.json (float64_audit.py --json), NAME.exit, NAME.time, NAME.err;
                         I1191-dh370/runs3 of the raw-data repository: I1175-win2/runs2 (63 runs on main 906de79c, the 54 that import a file main
                         changed since rerun on main 85eff963: runs2/RERUN.txt) and the three runs of the producers added by #1191 (one specs.txt
                         line each, name|cwd|timeout|script|args)
        PILOT.json       check_numbers.py run under float64_audit.py (the checks that compute in process, and each check's own arithmetic):
                         python3 float64_audit.py --json=PILOT.json check_numbers.py, from the repository's root
        NOT_RUN.json     data/float64_audit_not_run.json: script -> why it has no valid run
        OUT.csv          the table (data/float64_audit.csv); SCRIPTS.csv: one row per run
    python3 float64_audit_table.py --refresh ITEMS.json [TABLE.csv [OUT.csv]]
        TABLE.csv (default data/float64_audit.csv, rewritten in place unless OUT.csv is given) with its rows taken from ITEMS.json (--items):
        label, quoted and unit from the items, and margin, verdict, margin_result, verdict_result, tol_margin and tol_verdict computed from them
        and the row's stored err, err_result, tol_rel and tol_abs, as the builder computes them. Every other column is the check's own, the same in
        each of its rows, so a check whose items changed in number takes them from its first row. It needs no runs. A check of the items that has
        no row stops it with exit 2 (its runs are not in the table: the builder makes its rows), and a check with no item is dropped. Where a check
        has several tolerance rows the stored worst one is kept, which the builder could rank otherwise at another quoted value.
    python3 float64_audit_table.py --selftest [--mutate=margin|exclude|pool|notrun|transcription|resolved|stages|inventory|anchors|refresh]
        builds a table from planted inputs (a margin of 1e9, 2, 0.5, a call excluded from a path, a producer that was not run, a
        transcription, a check with no float64 call, two tolerance rows, a producer whose stage `norm` saw no call, two checks that read
        one script's two runs) and requires each row's verdict and coverage; exit 0 iff all hold. With --mutate the builder is broken in
        one place (margins x 1000, every exclusion ignored, the two runs of lam_fold_fit.py pooled again, a missing producer ignored, the
        transcription list emptied, the resolutions emptied, the stage registry ignored, the check for a check with no inventory entry
        removed, the sites cited by their lines, refresh keeping the stored margins) and the selftest must fail, exit 1. The selftest also
        refreshes the planted table from changed items (a quoted value and a label changed, an item added at quoted 0, a check dropped) and
        requires the result to be byte for byte the table the builder makes from those items.
    A check of ITEMS.json that INVENTORY.json lacks stops the builder with exit 2 and the names of the checks: each new check of check_numbers.py
    needs its entry (kind, producers) by hand before the table is rebuilt (#1175 step 1, #1191).
    --stages=FILE (before the arguments of the builder): the registry of stages, default float64_audit_stages.json beside INVENTORY.json
    --anchors=FILE (likewise): the registry of anchors, default float64_audit_anchors.json beside INVENTORY.json. A site is cited by its anchor, the
    function that makes the call (`path:qualname`, float64_audit_anchors.py), which an edit of the file does not move: the site's own `fn`, which
    float64_audit.py records, or, for a run made before it did, the registry's entry for its `file:line`. A site with neither stops the builder
    with exit 2 and the runs and lines (float64_audit_anchors.py --resolve makes the registry), and nothing is written.

A row's error is the largest relative float64 error of any audited call on the check's path: the calls of the check's own code (the pilot, found
through the calling chain) and of its producing scripts (their runs, whole-script maxima). It is a bound at the level of the check, not of the number.
The margin and the verdict are float64_audit.margin and float64_audit.verdict, whose bar was written before the runs. Rows: audited (the margin and verdict
of the worst call; err_result against the result; err_fitted, err_first and err_last for a fit's fitted values and first and last components),
tolerance (scipy.optimize and scipy.integrate calls: the tolerance given against the quoted last digit), audited, no float64 call (the runs reached no
routine of the list), transcription (a published number copied by hand), arithmetic, not run (a producer that was not run, with the reason).
Coverage: complete (every producer has a valid run and every stage of it saw its calls), partial (a producer has no valid run, or a stage of it saw none
of the calls that a full run of the stage sees: the column stages_no_calls names those stages, from data/float64_audit_stages.json, #1185), check only.
EXCLUDE names, per check, a function whose calls are left out of the check's path with the reason (the row says so). It applies to the
calls of the pilot and to those of a producer's runs alike: a run whose calls are all left out is not one of the check's runs.
RESOLVED names, per check, the issue that examined its BAD or WATCH rows and what it found; the column `resolved` carries it and the
verdict stays the bar's.
"""
import csv
import importlib.util
import json
import math
import os
import shutil
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
spec = importlib.util.spec_from_file_location("float64_audit", os.path.join(HERE, "float64_audit.py"))
fa = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fa)          # margin(), verdict(), BAR_OK, BAR_WATCH


def export_items(out):
    """every item of every check of check_numbers.py"""
    sys.path.insert(0, ROOT)
    os.chdir(ROOT)
    s = importlib.util.spec_from_file_location("check_numbers", os.path.join(ROOT, "check_numbers.py"))
    cn = importlib.util.module_from_spec(s)
    sys.modules["check_numbers"] = cn
    s.loader.exec_module(cn)
    rows = []
    for fn in cn.CHECKS:
        for label, val, q, unit, txt in fn():
            rows.append(dict(check=fn.__name__, label=str(label), computed=float(val) if isinstance(val, (int, float)) and math.isfinite(float(val)) else None, quoted=float(q), unit=float(unit)))
    json.dump(rows, open(out, "w", encoding="utf-8"), indent=0)
    print(len(rows), "items of", len(cn.CHECKS), "checks")


MUTATE = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
STAGES_PATH = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--stages=")), None)
ANCHORS_PATH = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--anchors=")), None)
sys.argv = [a for a in sys.argv if not a.startswith(("--mutate=", "--stages=", "--anchors="))]
if MUTATE == "margin":
    _margin = fa.margin
    fa.margin = lambda u, v, e: _margin(u, v, e) * 1000
EXCLUDE = {"f64_dinf_exact": {"f64_route": "the float64 route is the control whose error the check measures: none of its quoted numbers reads it"},
           "lam_fold": {"cmd_planted": "the planted run is graded in lam_fold_planted: none of this check's numbers reads it"},
           "lam_fold_planted": {"cmd_real": "the real run is graded in lam_fold: none of this check's numbers reads it"},
           "full_solves": {"extrapolate_fits": "it sets the err of the chain_fit rows past the comparison chains' frontier, which no number of this check "
                                               "reads: a dd row replaces each in delta_all.csv, and no item of this check moves when the fit is scaled by "
                                               "1 + 1e-9 or 0.5 or its level raised by 14, which moves items of other checks (extrap_reach.py)"},
           **{c: {"extrapolate_fits": "it sets the err of the chain_fit rows kept in delta_replaced.csv, which this check does not read: no item moves "
                                      "when the fit is scaled by 1 + 1e-9 or 0.5 or its level raised by 14, which moves items of other checks "
                                      "(extrap_reach.py)"}
              for c in ("kf21_rows", "lam_gauge_errs", "table_errs_all")},
           "join_krawczyk": {"th_pmax": "it picks the degree at which the tail theorem cuts its polynomials, an integer: the balls bound what lies past any degree"}}
if MUTATE == "exclude":
    EXCLUDE = {}
if MUTATE == "pool":
    EXCLUDE = {c: v for c, v in EXCLUDE.items() if not c.startswith("lam_fold")}
RESOLVED = {"lam_fold": "#1181 (main 870dd2e0): the quoted fits are la.lstsq in double-double at the optimum, and the float64 search moves no "
                        "quoted digit in 10 variants (all 34 rows of this check and lam_fold_planted hold). The search scales its columns by powers of "
                        "two (I1185b-dh370): the real run's worst call has err 1.9e-9 at cond 2.3e8, and the rows hold by a margin of 36 or more",
            "lam_fold_planted": "#1181: the planted run's worst call, err 6.1e-5 at cond 2.2e13, is a Nelder-Mead trial point of the search "
                                "(judge>form>nm>lin), which ranks values of the nonlinear parameters and moves no quoted digit; the run's final fits have err "
                                "up to 2.3e-9 at cond up to 3.1e8. The 2 rows read this run alone and hold by a margin of 589 or more; lam_fold leaves this run out of "
                                "its path and this check leaves out the real run"}
if MUTATE == "resolved":
    RESOLVED = {}


def excluded(c, via):
    """True when the calling chain runs through a function left out of check c's path"""
    k = via.split(">")
    return any(f in k for f in EXCLUDE.get(c, ()))


def on_path(c, via):
    """True when a call with this calling chain belongs to check c's path: c is in the chain and no excluded function is"""
    return c in via.split(">") and not excluded(c, via)


Q0 = 'quoted value 0: u / (e |v|) is not defined'      # the note of an audited row whose quoted value is 0


def refresh(items_p, table_p, out_p=None):
    """TABLE's rows rewritten from ITEMS (see --refresh above); 0, or 2 when a check of the items has no row"""
    items = json.load(open(items_p, encoding='utf-8'))
    with open(table_p, newline='', encoding='utf-8') as f:
        rd = csv.DictReader(f)
        cols, old = rd.fieldnames, list(rd)
    first = {}
    for r in old:
        first.setdefault(r['check'], r)
    new = sorted({it['check'] for it in items} - first.keys())
    if new:
        print(f"float64_audit_table --refresh: {len(new)} checks of {os.path.basename(items_p)} have no row in {table_p}: {', '.join(new)}\n"
              "their runs are not in the table: build it with the builder", file=sys.stderr)
        return 2
    gone = sorted(first.keys() - {it['check'] for it in items})
    out = []
    for it in items:
        t = first[it['check']]
        q, unit = float(it['quoted']), float(it['unit'])
        row = dict(t, label=str(it['label']), quoted=q, unit=unit)
        if t['status'] == 'audited':
            m = float(t['margin']) if MUTATE == 'refresh' else fa.margin(unit, q, float(t['err']))
            mr = fa.margin(unit, q, float(t['err_result']))
            rest = t['note'][len(Q0):].removeprefix('; ') if t['note'].startswith(Q0) else t['note']
            row.update(margin=m, verdict=fa.verdict(m), margin_result=mr, verdict_result=fa.verdict(mr),
                       note=(Q0 + ('; ' + rest if rest else '')) if q == 0 else rest)
        if t['tol_margin'] != '':
            tr = float(t['tol_rel']) if t['tol_rel'] != '' else None
            ta = float(t['tol_abs']) if t['tol_abs'] != '' else None
            cand = ([fa.margin(unit, q, tr)] if tr else []) + ([abs(unit) / ta] if ta else [])
            tm = min(cand) if cand else float('inf')
            row.update(tol_margin=tm, tol_verdict=fa.verdict(tm))
        out.append(row)
    key = lambda r: tuple(str(r[c]) for c in cols)      # noqa: E731
    changed = sum(1 for a, b in zip(old, out) if key(a) != key(b)) + abs(len(old) - len(out))
    with open(out_p or table_p, 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(out)
    print(f"refreshed {out_p or table_p}: {len(out)} rows from {len(items)} items ({len(old)} before), about {changed} rows differ in place"
          + (f"; checks with no item dropped: {', '.join(gone)}" if gone else ''))
    return 0


def selftest():
    """planted inputs through this script as a subprocess; the rows' verdicts against the ones fixed here"""
    import subprocess
    import tempfile

    def site(func, where, via, err, err_result=None, fn=None):
        e2 = err if err_result is None else err_result
        fn = "hp/" + where.replace(":", "_") + ":fn" if fn is None else fn           # a site of a run made before `fn` has none: the registry's
        return dict(func=func, where=where, fn=fn, calls=3, audited=3, max_err=err, max_err_result=e2, max_cond=1.0, tol=None, rows=[],
                    by_via={via: dict(audited=3, max_err=err, max_err_result=e2, max_cond=1.0)})

    def tol_site(via, rel):
        t = dict(tol_rel=rel, tol_abs=None, explicit=True)
        return dict(func="scipy.optimize.least_squares", where="x.py:1", fn="hp/x.py:tol", calls=1, audited=0, max_err=0.0, max_err_result=0.0, max_cond=0.0,
                    tol=t, rows=[], by_via={via: dict(t)})

    def item(c, label="v"):
        return dict(check=c, label=label, computed=1.0, quoted=1.0, unit=1e-3)

    pilot = dict(sites=[site("np.exp", "a.py:1", "main>c_ok>f", 1e-12), site("np.exp", "a.py:2", "main>c_watch>f", 5e-4),
                        site("np.exp", "a.py:3", "main>c_bad>f", 2e-3),
                        site("np.linalg.lstsq", "b.py:1", "main>f64_dinf_exact>fits>f64_route", 2e-3),
                        site("np.linalg.lstsq", "b.py:2", "main>f64_dinf_exact>fits>la_route", 1e-12),
                        tol_site("main>c_tol", 1e-8), tol_site("main>c_tolbad", 1e-2)])
    inv = [dict(check=c, kind=k, producers=p) for c, k, p in (
        ("lam_fold", "S", "hp/lam_fold_fit.py"), ("lam_fold_planted", "S", "hp/lam_fold_fit.py"), ("c_ok", "C", ""), ("c_watch", "C", ""), ("c_bad", "C", ""), ("f64_dinf_exact", "C", ""), ("s_ok", "S", "hp/ran.py"),
        ("s_notrun", "S", "hp/missing.py"), ("published_gamma", "S", "hp/none.py"), ("c_nofp", "C", ""), ("c_tol", "C", ""), ("c_tolbad", "C", ""),
        ("s_staged", "S", "hp/staged.py"), ("s_staged_ok", "S", "hp/staged_ok.py"))]
    items = [item(r["check"]) for r in inv]
    want = {"lam_fold": ("audited", "OK"), "lam_fold_planted": ("audited", "BAD"), "c_ok": ("audited", "OK"), "c_watch": ("audited", "WATCH"), "c_bad": ("audited", "BAD"), "f64_dinf_exact": ("audited", "OK"),
            "s_ok": ("audited", "OK"), "s_notrun": ("not run", "NOT RUN"), "published_gamma": ("transcription", "TRANSCRIPTION"),
            "c_nofp": ("audited, no float64 call", "OK"), "c_tol": ("tolerance", ""), "c_tolbad": ("tolerance", ""),
            "s_staged": ("audited", "OK"), "s_staged_ok": ("audited", "OK")}
    want_cov = {"s_ok": ("complete", ""), "s_notrun": ("check only", ""), "s_staged": ("partial", "norm"), "s_staged_ok": ("complete", "")}
    with tempfile.TemporaryDirectory() as d:
        runs = os.path.join(d, "runs")
        os.mkdir(runs)
        # two producers that run in stages (fit, norm, table): in `staged` the run of `norm` saw no call (it took its work from a stored file) and a
        # full run of it saw 3; in `staged_ok` every stage saw its calls and `table`, which has none in a full run, saw none
        stage_runs = [("staged_fit", "hp/staged.py", "fit --x", 4), ("staged_norm", "hp/staged.py", "norm --x", 0), ("staged_table", "hp/staged.py", "table", 0),
                      ("ok_fit", "hp/staged_ok.py", "fit --x", 4), ("ok_norm", "hp/staged_ok.py", "norm --x", 3), ("ok_table", "hp/staged_ok.py", "table", 0)]
        # one script's two runs, read by two checks: the real run is clean and the planted run is not, and each check is graded on its own run
        fold_runs = (("fold_real", "real", "cmd_real>judge>form>lin", 1e-14), ("fold_planted", "planted", "cmd_planted>judge>form>nm>lin", 2e-3))
        open(os.path.join(runs, "specs.txt"), "w").write("ran|.|60|hp/ran.py|\n" + "".join(f"{n}|.|60|{sc}|{a}\n" for n, sc, a, _ in stage_runs) +
                                                           "".join(f"{n}|.|60|hp/lam_fold_fit.py|{a}\n" for n, a, _, _ in fold_runs))
        json.dump(dict(sites=[site("np.exp", "r.py:1", "main", 1e-14, fn="")], skipped=[]), open(os.path.join(runs, "ran.json"), "w"))
        for n, a, via, err in fold_runs:
            json.dump(dict(sites=[site("np.linalg.lstsq", "l.py:1", via, err, fn="hp/l.py:lin")], skipped=[]), open(os.path.join(runs, n + ".json"), "w"))
        for n, sc, a, calls in stage_runs:
            st = site("np.polyfit", "s.py:1", "main", 1e-14, fn="")
            st.update(calls=calls, audited=calls)
            json.dump(dict(sites=[st] if calls else [], skipped=[]), open(os.path.join(runs, n + ".json"), "w"))
        for n in ["ran"] + [x[0] for x in stage_runs] + [x[0] for x in fold_runs]:
            for ext, v in (("exit", "0"), ("time", "1"), ("err", "")):
                open(os.path.join(runs, n + "." + ext), "w").write(v)
        stage_reg = {sc: dict(stages={"fit": dict(calls=4), "norm": dict(calls=3), "table": dict(calls=0)}) for sc in ("hp/staged.py", "hp/staged_ok.py")}
        reg = dict(anchors={"r.py:1": "hp/r.py:main", "s.py:1": "hp/s.py:stage"})
        for n, o in (("items", items), ("inv", inv), ("pilot", pilot), ("notrun", {"hp/missing.py": "over 30 min"}), ("float64_audit_stages", stage_reg), ("float64_audit_anchors", reg)):
            json.dump(o, open(os.path.join(d, n + ".json"), "w"))
        out, sc = os.path.join(d, "t.csv"), os.path.join(d, "s.csv")

        def build(items_json):
            cmd = [sys.executable, os.path.abspath(__file__)] + ([f"--mutate={MUTATE}"] if MUTATE else []) + [items_json, os.path.join(d, "inv.json")] + [
                runs, os.path.join(d, "pilot.json"), os.path.join(d, "notrun.json"), out, sc]
            return subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8")

        r = build(os.path.join(d, "items.json"))
        if r.returncode:
            print("builder exit", r.returncode, r.stderr.strip().splitlines()[-1:])
            return 1
        rows = {x["check"]: x for x in csv.DictReader(open(out, encoding="utf-8"))}
        scripts = {x["run"]: x for x in csv.DictReader(open(sc, encoding="utf-8"))}
        # refresh: the planted table refreshed from changed items must be the table the builder makes from them, byte for byte
        t0, t2, r2 = (os.path.join(d, n) for n in ("t0.csv", "t2.csv", "r2.csv"))
        shutil.copy(out, t0)
        items2 = []
        for x in items:
            if x["check"] == "c_nofp":
                continue                                    # a check dropped
            x = dict(x)
            if x["check"] in ("c_ok", "c_tol", "s_staged"):
                x.update(label="w", quoted=2.5)             # a label and a quoted value changed
            items2.append(x)
            if x["check"] == "c_watch":
                items2.append(dict(x, label="v0", quoted=0.0))   # an item added, at quoted 0
        json.dump(items2, open(os.path.join(d, "items2.json"), "w"))
        rb = build(os.path.join(d, "items2.json"))
        shutil.copy(out, t2)
        mut = [f"--mutate={MUTATE}"] if MUTATE else []
        rr = subprocess.run([sys.executable, os.path.abspath(__file__)] + mut + ["--refresh", os.path.join(d, "items2.json"), t0, r2],
                            capture_output=True, text=True, encoding="utf-8")
        refresh_ok = rb.returncode == 0 and rr.returncode == 0 and open(r2, "rb").read() == open(t2, "rb").read()
        json.dump(items + [item("c_new")], open(os.path.join(d, "items3.json"), "w"))
        rr3 = subprocess.run([sys.executable, os.path.abspath(__file__)] + mut + ["--refresh", os.path.join(d, "items3.json"), t0, r2],
                             capture_output=True, text=True, encoding="utf-8")
        refresh_new_ok = rr3.returncode == 2 and "c_new" in rr3.stderr
        # a check with no inventory entry: the builder must stop with exit 2 and name it, and write nothing
        json.dump(items + [item("c_unlisted")], open(os.path.join(d, "items_unlisted.json"), "w"))
        os.remove(out)
        r = build(os.path.join(d, "items_unlisted.json"))
        unlisted_ok = r.returncode == 2 and "c_unlisted" in r.stderr and not os.path.exists(out)
        # a run site with no `fn` and no entry in the registry: exit 2 with the run and the line, and no table
        json.dump(dict(anchors={"s.py:1": "hp/s.py:stage"}), open(os.path.join(d, "float64_audit_anchors.json"), "w"))
        os.remove(out) if os.path.exists(out) else None
        r2 = build(os.path.join(d, "items.json"))
        unresolved_ok = r2.returncode == 2 and "ran: r.py:1" in r2.stderr and not os.path.exists(out)
        json.dump(reg, open(os.path.join(d, "float64_audit_anchors.json"), "w"))
    bad = 0
    for c, (st, vd) in want.items():
        x = rows[c]
        ok = x["status"] == st and x["verdict"] == vd
        if c == "c_tol":
            ok &= x["tol_verdict"] == "OK"
        if c == "c_tolbad":
            ok &= x["tol_verdict"] == "BAD"
        if c == "f64_dinf_exact":
            ok &= "f64_route" in x["note"] or MUTATE is not None
        if c in want_cov:
            ok &= (x["coverage"], x["stages_no_calls"]) == want_cov[c]
        if c in ("lam_fold", "lam_fold_planted"):
            ok &= x["resolved"].startswith("#1181")
            ok &= x["runs"] == ("fold_real" if c == "lam_fold" else "fold_planted") and float(x["err"]) == (1e-14 if c == "lam_fold" else 2e-3)
        else:
            ok &= x["resolved"] == ""
        bad += not ok
        print(f"  {c:16s} status {x['status']!r}, verdict {x['verdict']!r}, tol {x['tol_verdict']!r}, coverage {x['coverage']!r} {x['stages_no_calls']!r}: "
              f"{'ok' if ok else 'WRONG, expected ' + repr((st, vd) + (want_cov.get(c, ()),))}")
    print(f"  {'refresh':16s} exit {rr.returncode}: {'ok, the same bytes as the builder' if refresh_ok else 'WRONG, expected the bytes the builder writes'}")
    bad += not refresh_ok
    print(f"  {'refresh c_new':16s} exit {rr3.returncode}: {'ok' if refresh_new_ok else 'WRONG, expected exit 2 and the check named'}")
    bad += not refresh_new_ok
    print(f"  {'c_unlisted':16s} builder exit {r.returncode}: {'ok' if unlisted_ok else 'WRONG, expected exit 2, the check named and no table'}")
    bad += not unlisted_ok
    print(f"  {'no anchor':16s} builder exit {r2.returncode}: {'ok' if unresolved_ok else 'WRONG, expected exit 2, the run and the line named and no table'}")
    bad += not unresolved_ok
    # each site is cited by its anchor, not by its line: the pilot's from its `fn`, a run's from the registry, the tolerance row's and the run table's too
    cite = {("c_ok", rows["c_ok"]["where"]): "hp/a.py_1:fn", ("c_watch", rows["c_watch"]["where"]): "hp/a.py_2:fn", ("s_ok", rows["s_ok"]["where"]): "hp/r.py:main",
            ("s_staged", rows["s_staged"]["where"]): "hp/s.py:stage", ("c_tol", rows["c_tol"]["tol_func"]): "scipy.optimize.least_squares at hp/x.py:tol",
            ("run ran", scripts["ran"]["worst_where"]): "hp/r.py:main", ("run staged_fit", scripts["staged_fit"]["worst_where"]): "hp/s.py:stage"}
    for (what, got), want_ in cite.items():
        print(f"  {what:16s} cited as {got!r}: {'ok' if got == want_ else 'WRONG, expected ' + repr(want_)}")
        bad += got != want_
    print("selftest:", "PASS" if not bad else f"FAIL ({bad} rows)")
    return 1 if bad else 0


if "--selftest" in sys.argv:
    sys.exit(selftest())
if len(sys.argv) == 3 and sys.argv[1] == "--items":
    export_items(sys.argv[2])
    sys.exit(0)
if 3 <= len(sys.argv) <= 5 and sys.argv[1] == "--refresh":
    sys.exit(refresh(sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else os.path.join(ROOT, "data", "float64_audit.csv"),
                     sys.argv[4] if len(sys.argv) > 4 else None))
if len(sys.argv) != 8:
    print(__doc__)
    sys.exit(2)
items_p, inv_p, rundir, pilot_p, notrun_p, out_p, scripts_p = sys.argv[1:8]
items = json.load(open(items_p, encoding='utf-8'))
inv = {r['check']: r for r in json.load(open(inv_p, encoding='utf-8'))}
unlisted = sorted({it['check'] for it in items} - inv.keys())
if unlisted and MUTATE != "inventory":
    print(f"float64_audit_table: {len(unlisted)} checks of {os.path.basename(items_p)} have no entry in {inv_p}: {', '.join(unlisted)}\n"
          "add each (kind S, C or A and its producers, #1175 step 1) and run again", file=sys.stderr)
    sys.exit(2)
pilot = json.load(open(pilot_p, encoding='utf-8'))
NOT_RUN = json.load(open(notrun_p, encoding='utf-8'))          # script -> reason, for producers with no valid run
TRANSCRIPTION = {'published_gamma', 'published_matter', 'rt_delta_d4', 'lowD_limits'}   # t5: marked transcription, no float64 row
if MUTATE == "transcription":
    TRANSCRIPTION = set()
STAGES = {}                      # producer script -> {stage: calls a full run of the stage saw}: float64_audit_stages.json (#1185)
_sp = STAGES_PATH or os.path.join(os.path.dirname(os.path.abspath(inv_p)), 'float64_audit_stages.json')
if os.path.exists(_sp) and MUTATE != "stages":
    STAGES = {k: {st: v['calls'] for st, v in e['stages'].items()} for k, e in json.load(open(_sp, encoding='utf-8')).items() if not k.startswith('_')}

ANCHORS = {}                     # file:line of a site of a run made before float64_audit.py recorded `fn` -> its anchor: float64_audit_anchors.json (#1185)
_ap = ANCHORS_PATH or os.path.join(os.path.dirname(os.path.abspath(inv_p)), 'float64_audit_anchors.json')
if os.path.exists(_ap):
    ANCHORS = json.load(open(_ap, encoding='utf-8'))['anchors']
UNRESOLVED = set()               # (run, file:line) of the sites cited that have neither


def anchor(s, who):
    """the anchor of a site: the function that makes the call, from the site's `fn` or the registry's entry for its line; the line itself under --mutate=anchors"""
    a = None if MUTATE == "anchors" else s.get('fn') or ANCHORS.get(s['where'])
    if not a:
        if MUTATE != "anchors":
            UNRESOLVED.add((who, s['where']))
        return s['where']
    return a


specs = {}
for line in open(os.path.join(rundir, 'specs.txt'), encoding='utf-8'):
    if line.startswith('#') or not line.strip():
        continue
    n, cwd, to, script, args = (line.rstrip('\n').split('|') + [''])[:5]
    specs[n] = dict(cwd=cwd, script=script, args=args, timeout=int(to))


def read(n, ext):
    p = os.path.join(rundir, n + '.' + ext)
    return open(p, encoding='utf-8', errors='replace').read() if os.path.exists(p) else None


runs = {}
for n, sp in specs.items():
    ex = read(n, 'exit')
    if ex is None:
        continue
    j = None
    jp = os.path.join(rundir, n + '.json')
    if os.path.exists(jp):
        try:
            j = json.load(open(jp, encoding='utf-8'))
        except Exception:
            j = None
    err = read(n, 'err') or ''
    code = int(ex.strip())
    crashed = 'Traceback' in err or code in (124, 137, 9) or (code not in (0, 1) and 'usage' in err.lower())
    why = ''
    if code == 124:
        why = f"over {sp['timeout'] // 60} min: stopped at the timeout (cost at least {sp['timeout']} s)"
    elif crashed:
        last = [l for l in err.strip().splitlines() if l.strip()][-1:] or ['']
        why = 'stopped by an error: ' + last[0][:160]
    runs[n] = dict(name=n, script=sp['script'], exit=code, seconds=float(read(n, 'time') or 0), json=j, args=sp['args'], valid=(j is not None and not crashed), why=why)


EXTRA = ('err_fitted', 'err_first', 'err_last')
SITE = ('err_median', 'err_p90', 'err_last')            # the audited calls of the worst site: median, 90th percentile and last call (site_ prefix in the table)


def agg(sites, who, via_filter=None):
    """(err, err_result, cond, func, anchor, audited calls, extras) of the worst audited site; extras: the fit rows' fitted-value and component errors"""
    best, n = None, 0
    for s in sites:
        if s.get('tol') is not None:
            continue
        if via_filter is None:
            cands = [(s['max_err'], s['max_err_result'], s['max_cond'], s['audited'])]
        else:
            cands = [(v['max_err'], v['max_err_result'], v['max_cond'], v['audited']) for k, v in s.get('by_via', {}).items() if via_filter(k) and 'max_err' in v]
        for e, er, c, a in cands:
            n += a
            if best is None or e > best[0]:
                kept = [r for r in s.get('rows', []) if 'err' in r and (via_filter is None or via_filter(r.get('via', '')))]
                rx = max(kept, key=lambda r: r['err']) if kept else {}
                ex = {k: rx[k] for k in EXTRA if k in rx}
                ex.update({'site_' + k: s[k] for k in SITE if k in s})
                ex['site_calls'] = s['calls']
                best = (e, er, c, s['func'], s, ex)
    return (best[:3] + (best[3], anchor(best[4], who), n, best[5])) if best else (None, None, None, None, None, n, {})


def tolrows(sites, who, via_filter=None):
    out = []
    for s in sites:
        if s.get('tol') is None:
            continue
        if via_filter is None:
            r = s['tol']
            out.append((r.get('tol_rel'), r.get('tol_abs'), s['func'], anchor(s, who), r.get('explicit')))
        else:
            for k, v in s.get('by_via', {}).items():
                if via_filter(k) and 'tol_rel' in v:
                    out.append((v['tol_rel'], v['tol_abs'], s['func'], anchor(s, who), v.get('explicit')))
    return out


per_check = {}
for c, r in inv.items():
    own = agg(pilot['sites'], 'the pilot', via_filter=lambda k, c=c: on_path(c, k))
    own_tol = tolrows(pilot['sites'], 'the pilot', via_filter=lambda k, c=c: on_path(c, k))
    ev = []
    if own[0] is not None or own_tol:
        ev.append(dict(source='check_numbers.py in process', err=own[0], err_result=own[1], cond=own[2], func=own[3], where=own[4], calls=own[5], extras=own[6], tol=own_tol, runs=['pilot_check_numbers']))
    needed = [p for p in r['producers'].split(';') if p] if r['kind'] == 'S' else []
    missing = []
    ran_names = []
    gaps = []
    for p in needed:
        good = [x for x in runs.values() if x['script'] == p and x['valid']]
        if not good:
            bad = [x for x in runs.values() if x['script'] == p]
            missing.append((p, '; '.join(sorted({x['why'] for x in bad if x['why']})) or NOT_RUN.get(p, 'no run')))
            continue
        if STAGES.get(p):                # the calls each stage's run saw against those of a full run of the stage
            seen = {}
            for x in good:
                st = (x['args'].split() or [''])[0]
                seen[st] = seen.get(st, 0) + fa.run_calls(x['json']['sites'])
            gaps += [(os.path.basename(p) + ':' if len(needed) > 1 else '') + st for st in fa.stage_coverage(seen, STAGES[p])[1]]
        for x in good:
            vf = (lambda k, c=c: not excluded(c, k)) if EXCLUDE.get(c) else None      # a run's chains begin at its own entry function, not at the check
            a = agg(x['json']['sites'], x['name'], via_filter=vf)
            tr = tolrows(x['json']['sites'], x['name'], via_filter=vf)
            if vf and a[0] is None and not tr:
                continue
            ev.append(dict(source=f"producer {p} ({x['name']})", err=a[0], err_result=a[1], cond=a[2], func=a[3], where=a[4], calls=a[5], extras=a[6], tol=tr, runs=[x['name']]))
            ran_names.append(x['name'])
    per_check[c] = dict(ev=ev, missing=[] if MUTATE == "notrun" else missing, needed=needed, ran=ran_names, gaps=gaps)

out_rows = []
for it in items:
    c = it['check']
    r = inv[c]
    pc = per_check[c]
    q, unit = it['quoted'], it['unit']
    cov = 'complete' if not (pc['missing'] or pc['gaps']) else ('partial' if pc['ran'] or pc['ev'] else 'check only')
    row = dict(check=c, label=it['label'], quoted=q, unit=unit, kind=r['kind'], producers=r['producers'], coverage=cov, stages_no_calls=';'.join(pc['gaps']), status='', runs=';'.join(sorted({n for e in pc['ev'] for n in e['runs']})),
               err='', err_result='', cond='', func='', where='', calls_audited='', margin='', verdict='', margin_result='', verdict_result='', err_fitted='', err_first='', err_last='', site_err_median='', site_err_p90='', site_err_last='', site_calls='',
               tol_rel='', tol_abs='', tol_func='', tol_margin='', tol_verdict='', note='', resolved=RESOLVED.get(c, ''))
    if c in TRANSCRIPTION:
        row.update(coverage='-', status='transcription', verdict='TRANSCRIPTION', note='the published side is a transcription from a paper, not computed: no float64 row')
        out_rows.append(row)
        continue
    evs = [e for e in pc['ev'] if e['err'] is not None]
    tols = [t for e in pc['ev'] for t in e['tol'] if t[0] is not None or t[1] is not None]
    if evs:
        w = max(evs, key=lambda e: e['err'])
        m = fa.margin(unit, q, w['err'])
        mr = fa.margin(unit, q, max(e['err_result'] for e in evs))
        row.update(status='audited', err=w['err'], err_result=w['err_result'], cond=w['cond'], func=w['func'], where=w['where'], calls_audited=sum(e['calls'] for e in evs), **w.get('extras', {}),
                   margin=m, verdict=fa.verdict(m), margin_result=mr, verdict_result=fa.verdict(mr))
        if q == 0:
            row['note'] = 'quoted value 0: u / (e |v|) is not defined'
    if tols:
        worst = None
        for tr, ta, func, where, ex in tols:
            cand = ([fa.margin(unit, q, tr)] if tr else []) + ([abs(unit) / ta] if ta else [])
            mg = min(cand) if cand else float('inf')
            if worst is None or mg < worst[0]:
                worst = (mg, tr, ta, func, where, ex)
        row.update(tol_rel=worst[1] if worst[1] is not None else '', tol_abs=worst[2] if worst[2] is not None else '', tol_func=f"{worst[3]} at {worst[4]}" + ('' if worst[5] else ' (default)'),
                   tol_margin=worst[0], tol_verdict=fa.verdict(worst[0]))
        if not row['status']:
            row.update(status='tolerance')
    if not row['status']:
        if cov == 'complete':
            row.update(status='audited, no float64 call', verdict='OK', note='the audited runs reached no routine of the list on the path (mpmath, flint, python or stored data)')
        elif r['kind'] == 'A':
            row.update(status='arithmetic', verdict='NO FLOAT64 ROW')
        else:
            row.update(status='not run', verdict='NOT RUN')
    if pc['gaps']:
        row['note'] = (row['note'] + '; ' if row['note'] else '') + 'stages with no audited call, though a full run of each has some: ' + ', '.join(pc['gaps'])
    if pc['missing']:
        row['note'] = (row['note'] + '; ' if row['note'] else '') + 'producer not run: ' + '; '.join(f"{p} ({why})" for p, why in pc['missing'])[:600]
    if EXCLUDE.get(c):
        row['note'] = (row['note'] + '; ' if row['note'] else '') + 'left out of the path: ' + '; '.join(f"{f} ({why})" for f, why in EXCLUDE[c].items())
    out_rows.append(row)

script_rows = []
for n, x in sorted(runs.items()):
    j = x['json']
    sites = j['sites'] if j else []
    a = agg(sites, n)
    na = sum(v['count'] for v in j['skipped']) if j else ''
    script_rows.append([n, x['script'], x['args'][:90], x['exit'], x['seconds'], x['valid'], sum(1 for s in sites if s.get('tol') is None), a[5], sum(1 for s in sites if s.get('tol') is not None),
                        a[0] if a[0] is not None else '', a[2] if a[2] is not None else '', a[3] or '', a[4] or '', na, x['why']])
if UNRESOLVED:
    print(f"float64_audit_table: {len(UNRESOLVED)} sites have neither `fn` nor an entry in {_ap}:\n" + '\n'.join(f"  {w}: {l}" for w, l in sorted(UNRESOLVED)) +
          "\nrun float64_audit_anchors.py --resolve for the runs, or make the pilot again with the current float64_audit.py", file=sys.stderr)
    sys.exit(2)

cols = list(out_rows[0].keys())
with open(out_p, 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, fieldnames=cols)
    w.writeheader()
    w.writerows(out_rows)

with open(scripts_p, 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f)
    w.writerow(['run', 'script', 'args', 'exit', 'seconds', 'valid', 'sites', 'calls_audited', 'tolerance_sites', 'worst_err', 'worst_cond', 'worst_func', 'worst_where', 'not_audited', 'why'])
    w.writerows(script_rows)
print(len(out_rows), 'rows')
print('status', dict(Counter(r['status'] for r in out_rows)))
print('verdict', dict(Counter(r['verdict'] for r in out_rows)))
print('coverage', dict(Counter(r['coverage'] for r in out_rows)))
print('verdict vs result', dict(Counter(r['verdict_result'] for r in out_rows if r['status'] == 'audited')))
print('tolerance verdict', dict(Counter(r['tol_verdict'] for r in out_rows if r['tol_verdict'])))
print('checks per verdict', dict(Counter((r['check'], r['verdict']) for r in out_rows if r['verdict'] in ('BAD', 'WATCH')).most_common(30)))
