"""Planted faults for every_m_compare.py (#360 review): which does the comparison code catch?

    python3 every_m_review_faults.py --fine DIR --stored DIR --selection FILE --first_log FILE --second_json FILE --csv data/every_m_review_faults.csv

DIR are folders of centre_M*.json with their csv (raw-data repository, I360-everyM-dh610/fine and /cut2), FILE the selection
rule's newton_p3_320.json (I360-macm3/m9), nk_point's log of the M = 9 run and the second program's verify json.

Each fault is a change to the module every_m_compare (a function replaced, a table edited, a centre file edited) made in
memory, run through the same entry point as the command line, and undone. 'expect' is what the review found by reading:
caught (exit != 0) or blind (exit 0, the fault changes no verdict). Exit 0 if every outcome equals its expectation and the
unfaulted runs pass; exit 1 otherwise. --mutate=baseline plants a shift into the unfaulted run, which must make it exit 1.
Needs python-flint; no np.longdouble.
"""
import argparse, contextlib, copy, csv, io, json, os, sys, tempfile
from types import SimpleNamespace
from flint import arb

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import every_m_compare as E

ROOT = E.ROOT


def run(entry, **kw):
    ns = dict(centres=None, centre=None, selection=None, csv=None, require_inner=False, csv_in=None,
              csv_trunc=os.path.join(ROOT, "solver/inner_conv/data/trunc_cut.csv"), first_log=None, second_json=None,
              zeros=os.path.join(ROOT, "solver/inner_stokes/data/zeros_by_M.csv"), mutate=None)
    ns.update(kw)
    buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf):
            code = entry(SimpleNamespace(**ns))
    except BaseException as e:                     # a crash counts as a stop, and is marked as one
        return 99, f"{type(e).__name__}: {str(e)[:70]}"
    lines = buf.getvalue().strip().splitlines()
    return code, (lines[-1] if lines else "")


class Patch:
    """replace attributes of the module, restore on exit"""
    def __init__(self, **kw): self.kw = kw
    def __enter__(self):
        self.old = {k: getattr(E, k) for k in self.kw}
        for k, v in self.kw.items(): setattr(E, k, v)
    def __exit__(self, *a):
        for k, v in self.old.items(): setattr(E, k, v)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--fine", required=True); ap.add_argument("--stored", required=True)
    ap.add_argument("--selection", required=True); ap.add_argument("--first_log", required=True); ap.add_argument("--second_json", required=True)
    ap.add_argument("--csv", default=None); ap.add_argument("--mutate", default=None, choices=["baseline"])
    a = ap.parse_args()
    fine_csv = os.path.join(a.fine, "nk_cut_second_fine.csv"); stored_csv = os.path.join(a.stored, "nk_cut_second.csv")
    tmp = tempfile.mkdtemp(prefix="emrf_")
    rows = []; st = {"wrong": 0}

    def case(name, entry, expect, setting="fine", patch=None, edit=None, **kw):
        cdir, cin = (a.fine, fine_csv) if setting == "fine" else (a.stored, stored_csv)
        if edit:                                     # edit a copy of the centre files
            d2 = os.path.join(tmp, name.replace(" ", "_")); os.makedirs(d2, exist_ok=True)
            for f in os.listdir(cdir):
                if f.startswith("centre_M") and f.endswith(".json") and "verify" not in f:
                    dd = json.load(open(os.path.join(cdir, f))); dd = edit(dd); json.dump(dd, open(os.path.join(d2, f), "w"))
            cdir = d2
        args = dict(kw)
        if entry in (E.run_old, E.run_box): args.update(centres=cdir, csv_in=cin)
        if entry is E.run_m9: args.update(centre=os.path.join(cdir, "centre_M9.json"), selection=a.selection, csv_in=stored_csv)
        if entry is E.run_programs and "first_log" not in kw: args.update(csv_in=cin)
        if a.mutate == "baseline" and name.startswith("baseline"): args["mutate"] = "shift"
        if patch:
            with patch: code, last = run(entry, **args)
        else: code, last = run(entry, **args)
        got = "caught" if code != 0 else "blind"
        ok = got == expect; st["wrong"] += not ok
        rows.append([name, setting, expect, got, code, last[:90]])
        print(f"{'ok   ' if ok else 'WRONG'} {name:46s} {setting:6s} expect {expect:6s} got {got:6s} exit {code:2d}  {last[:70]}")

    # the unfaulted runs
    case("baseline old", E.run_old, "blind"); case("baseline box", E.run_box, "blind")
    case("baseline box require_inner", E.run_box, "blind", require_inner=True)
    case("baseline m9 (fine centre, stored bar)", E.run_m9, "blind"); case("baseline m9 stored centre", E.run_m9, "blind", setting="stored"); case("baseline programs", E.run_programs, "blind")
    case("baseline box stored", E.run_box, "blind", setting="stored")
    case("baseline box stored require_inner", E.run_box, "caught", setting="stored", require_inner=True)

    # F1: the ball's radius is dropped (centre point only)
    case("F1 old: radius r_min ignored", E.run_old, "blind",
         edit=None, patch=Patch(inside=lambda x, lo, hi: (bool(x.mid() > lo) and bool(x.mid() < hi), float(((x.mid() - lo) / (hi - lo)).mid()))))
    # F2: the radius of omega/omega_inf multiplied by W_INF instead of divided
    src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "every_m_compare.py")).read()

    def with_source(repl):
        """a copy of the module with one line of text changed"""
        new = src
        for o, n in repl:
            assert o in new, o
            new = new.replace(o, n)
        mod = {"__file__": os.path.join(os.path.dirname(os.path.abspath(__file__)), "every_m_compare.py"), "__name__": "every_m_compare_faulty"}; exec(compile(new, "every_m_compare_faulty", "exec"), mod)
        return mod
    def case_src(name, fn, expect, repl, setting="fine", **kw):
        m = with_source(repl)
        cdir, cin = (a.fine, fine_csv) if setting == "fine" else (a.stored, stored_csv)
        args = dict(kw)
        if fn in ("run_old", "run_box"): args.update(centres=cdir, csv_in=cin)
        if fn == "run_m9": args.update(centre=os.path.join(cdir, "centre_M9.json"), selection=a.selection, csv_in=stored_csv)
        if fn == "run_programs": args.update(csv_in=cin)
        ns = dict(centres=None, centre=None, selection=None, csv=None, require_inner=False, csv_in=None,
                  csv_trunc=os.path.join(ROOT, "solver/inner_conv/data/trunc_cut.csv"), first_log=None, second_json=None,
                  zeros=os.path.join(ROOT, "solver/inner_stokes/data/zeros_by_M.csv"), mutate=None); ns.update(args)
        buf = io.StringIO()
        try:
            with contextlib.redirect_stdout(buf): code = m[fn](SimpleNamespace(**ns))
            last = (buf.getvalue().strip().splitlines() or [""])[-1]
        except BaseException as e:
            code, last = 99, f"{type(e).__name__}: {str(e)[:70]}"
        got = "caught" if code != 0 else "blind"; ok = got == expect; st["wrong"] += not ok
        rows.append([name, setting, expect, got, code, last[:90]])
        print(f"{'ok   ' if ok else 'WRONG'} {name:46s} {setting:6s} expect {expect:6s} got {got:6s} exit {code:2d}  {last[:70]}")

    case_src("F2 old: omega radius times W_INF", "run_old", "blind", [("r = rmin / W_INF if name == \"w\" else rmin", "r = rmin * W_INF if name == \"w\" else rmin")])
    case_src("F2b old: omega radius times W_INF", "run_old", "caught", [("r = rmin / W_INF if name == \"w\" else rmin", "r = rmin * W_INF if name == \"w\" else rmin")], setting="stored")
    case_src("F3 box: radius r_min x 1e15", "run_box", "blind", [("rmin = arb(radii[M][\"radius_zero\"]); f, h, ws, src = UNIQUE[M]", "rmin = arb(radii[M][\"radius_zero\"]) * arb(\"1e15\"); f, h, ws, src = UNIQUE[M]")])
    case_src("F3b box require_inner: radius x 1e15", "run_box", "caught", [("rmin = arb(radii[M][\"radius_zero\"]); f, h, ws, src = UNIQUE[M]", "rmin = arb(radii[M][\"radius_zero\"]) * arb(\"1e15\"); f, h, ws, src = UNIQUE[M]")], require_inner=True)
    case_src("F3c box: radius r_min x 1e30 (outer fails)", "run_box", "caught", [("rmin = arb(radii[M][\"radius_zero\"]); f, h, ws, src = UNIQUE[M]", "rmin = arb(radii[M][\"radius_zero\"]) * arb(\"1e30\"); f, h, ws, src = UNIQUE[M]")])
    case_src("F4 box: chart tilt C and Gamma dropped", "run_box", "blind", [("x = ball(n) - ph[2 + i] - C[i][0] * xo[0] - C[i][1] * xo[1]", "x = ball(n) - ph[2 + i]"),
                                                                               ("if G is not None: x = x - (G[i][0] * xo[0] * xo[0] + 2 * G[i][1] * xo[0] * xo[1] + G[i][2] * xo[1] * xo[1]) / 2", "pass")], require_inner=True)
    case_src("F4b box stored: chart tilt C dropped", "run_box", "blind", [("x = ball(n) - ph[2 + i] - C[i][0] * xo[0] - C[i][1] * xo[1]", "x = ball(n) - ph[2 + i]")], setting="stored")
    case_src("F5 box: typed inner width 1e-27 -> 1e-17 (M=5)", "run_box", "blind", [("5: (\"A_M2_chart_M5.json\", \"9e-19\", [\"1e-26\", \"1e-27\"]", "5: (\"A_M2_chart_M5.json\", \"9e-19\", [\"1e-16\", \"1e-17\"]")], require_inner=True)
    case_src("F5b box stored: typed inner width 1e-27 -> 1e-17", "run_box", "blind", [("5: (\"A_M2_chart_M5.json\", \"9e-19\", [\"1e-26\", \"1e-27\"]", "5: (\"A_M2_chart_M5.json\", \"9e-19\", [\"1e-16\", \"1e-17\"]")], setting="stored")
    case_src("F6 old: A = -Im Y(0,-1)", "run_old", "caught", [("v[\"A\"] = im(-1);", "v[\"A\"] = -im(-1);")])
    case_src("F7 old: C_nu = -Re Y", "run_old", "caught", [("v[f\"C{nu}\"] = re(nu)", "v[f\"C{nu}\"] = -re(nu)")])
    case_src("F8 old: B_nu = +Im Y (sign of the harmonic)", "run_old", "caught", [("v[f\"B{nu}\"] = -im(nu)", "v[f\"B{nu}\"] = im(nu)")])
    case_src("F9 old: contains() tested with <=, strict dropped", "run_old", "blind", [("ok = bool(x > lo) and bool(x < hi)", "ok = bool(x >= lo) and bool(x <= hi)")])
    case_src("F10 programs: Delta_2 of the next M", "run_programs", "caught", [("D2 = arb(p2[M][\"Delta\"]) + arb(0, arb(p2[M][\"Delta_radius\"]).upper())", "D2 = arb(p2[M + 2 if M + 2 in p2 else M - 2][\"Delta\"]) + arb(0, arb(p2[M + 2 if M + 2 in p2 else M - 2][\"Delta_radius\"]).upper())")])
    case_src("F11 programs: radii taken as mid error only", "run_programs", "caught", [("d = abs(D1.mid() - D2.mid()); r = (D1.rad() + D2.rad())", "d = abs(D1.mid() - D2.mid()); r = (D1.rad() + D2.rad()) / 1000")])
    case_src("F12 m9: bar = r_min of the fine setting", "run_m9", "caught", [("rmin = arb(row[\"radius_zero\"]); rmax = arb(row[\"radius_unique\"])", "rmin = arb(\"1.5e-40\"); rmax = arb(row[\"radius_unique\"])")])
    case_src("F13 m9: selection B5 moved by 1e-10", "run_m9", "caught", [("sel = {n: arb(s) for n, s in zip(ns, h)}", "sel = {n: arb(s) for n, s in zip(ns, h)}; sel[\"B5\"] = sel[\"B5\"] + arb(\"1e-10\")")])
    case_src("F14 m9: omega not divided by W_INF in the selection", "run_m9", "caught", [("sel = {n: arb(s) for n, s in zip(ns, h)}", "sel = {n: arb(s) for n, s in zip(ns, h)}; sel[\"w\"] = sel[\"w\"] * W_INF")])
    case_src("F15 m9: bar 1e3 times r_min (a looser gate)", "run_m9", "blind", [("r = rmin / W_INF if n == \"w\" else rmin\n        d = abs(v[n] - sel[n]).mid()", "r = 1000 * rmin / W_INF if n == \"w\" else 1000 * rmin\n        d = abs(v[n] - sel[n]).mid()")])
    # F16 and F17 edit the centre file: Y_(0,3) off by 1e-9 / conj symmetry broken
    def f16(d):
        if d["M"] < 3: return d
        k = d["S"]
        for sg in (3, -3): d["Yre"][0][d["M"] + sg] = str(int(d["Yre"][0][d["M"] + sg]) + (10 ** 9 << (k - 30)))
        return d
    def f17(d):
        if d["M"] < 3: return d
        d["Yim"][0][d["M"] - 3] = str(int(d["Yim"][0][d["M"] - 3]) + 1); return d      # caught by the program's own assertion
    case("F16 centre file: C_3 moved by 1e-9", E.run_old, "caught", edit=f16)
    case("F17 centre file: conjugate symmetry broken by 1 ulp", E.run_old, "caught", edit=f17)
    case("F18 centre file: omega moved by 1e-16", E.run_old, "caught", edit=lambda d: (d.__setitem__("w", str(int(d["w"]) + (10 ** 16 << (d["S"] - 53)))) or d))
    case("F19 centre file: omega moved by 1e-24", E.run_old, "blind", edit=lambda d: (d.__setitem__("w", str(int(d["w"]) + (1 << (d["S"] - 80)))) or d))

    wrong = st["wrong"]
    print(f"{wrong} outcomes differ from the expectation" if wrong else "all outcomes as expected")
    if a.csv:
        with open(a.csv, "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n"); w.writerow(["fault", "setting", "expected", "got", "exit", "last_line"]); w.writerows(rows)
    return 1 if wrong else 0


if __name__ == "__main__":
    sys.exit(main())
