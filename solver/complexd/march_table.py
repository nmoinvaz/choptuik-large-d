"""
The step 4 table: for each target D of the march, Delta of the solve, the formula's Delta_f, their difference, the same-N
real-axis offset at that Re D (Delta_real - Delta_f, solved with the same RK counts), the remainder (difference - offset),
and the change of Delta at N2 = 1.5 N where it was solved (refine_c.py). The remainder is what the continuation can be
judged by: the raw difference mostly repeats the real-axis error. All three are single solves of a floor-limited problem,
so each carries the weak-mode noise of a solve (about 1e-7 at N 48, notes in the issue's posts); none is a bound.

--vs MARCH.jsonl takes the last column from a march at another N instead (Delta of this march less Delta of that one, at
the same D, blank where that march has no point at the D): the change of Delta with the resolution.
--targets RE:IM ... replaces the rows (default: the issue's six points).

usage: python3 march_table.py MARCH.jsonl [MARCH2.jsonl ...] --real RE=STATE.npz ... [--refine refine_c.jsonl]
                              [--vs MARCH_N2.jsonl --vslabel "N 48 − N 32"] [--targets 10:2 5:1 ...] [--md out.md]
"""
import argparse, json, sys, os
import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from formula_cont import DPS, Formula   # noqa: E402

TARGETS = [(10.0, 0.25), (10.0, 0.5), (10.0, 1.0), (10.0, 2.0), (5.0, 1.0), (20.0, 1.0)]


def fmt(x):
    return f"{x:+.3e}"


def main():
    mp.mp.dps = DPS
    ap = argparse.ArgumentParser()
    ap.add_argument("march", nargs="+", help="march jsonl files, the later ones win for a repeated D")
    ap.add_argument("--real", nargs="+", required=True, help="RE=STATE.npz of the real-axis states (same N, same RK counts)")
    ap.add_argument("--refine", default=None)
    ap.add_argument("--vs", nargs="+", default=None)
    ap.add_argument("--vslabel", default="N′ change")
    ap.add_argument("--targets", nargs="+", default=None)
    ap.add_argument("--md", default=None)
    a = ap.parse_args()
    f = Formula()
    targets = TARGETS if a.targets is None else [tuple(float(x) for x in t.split(":")) for t in a.targets]
    recs = [json.loads(l) for m in a.march for l in open(m)]
    ok = {}
    for r in recs:
        if r["ok"]:
            ok[(r["D_re"], r["D_im"])] = r
    off = {}
    for s in a.real:
        re, path = s.split("=")
        d = np.load(path)
        Df = f.value(f.D(re))
        off[float(re)] = (float(np.real(d["z"][-1])) - float(Df.real), float(np.real(d["z"][-1])))
    vs = {}
    for m in a.vs or []:
        for l in open(m):
            r = json.loads(l)
            if r["ok"]:
                vs[(r["D_re"], r["D_im"])] = r
    ref = {}
    if a.refine:
        for l in open(a.refine):
            r = json.loads(l)
            ref[(r["D_re"], r["D_im"])] = r
    rows, out = [], []
    col = a.vslabel if a.vs else "N′ change (N′ = 72)"
    has = bool(a.vs or a.refine)
    hdr = (f"| D | Δ(solve) | Δ_f | solve − Δ_f | real-axis offset | remainder |" + (f" {col} |" if has else "") + "\n"
           "|---|---|---|---|---|---|" + ("---|" if has else ""))
    out.append(hdr)
    for target in targets:
        key, note = target, ""
        if key not in ok:
            # a Re leg that stopped short: the converged point nearest to the target on that line, flagged
            near = [k for k in ok if k[1] == target[1] and k[0] != 10.0 and abs(k[0] - target[0]) < abs(10.0 - target[0])]
            if not near:
                out.append(f"| {target[0]:.10g}{target[1]:+g}i | not reached | | | | |" + (" |" if has else ""))
                continue
            key = min(near, key=lambda k: abs(k[0] - target[0]))
            note = f" (nearest reached to {target[0]:.10g}{target[1]:+g}i)"
        r = ok[key]
        Df = mp.mpc(r["Delta_f_re"], r["Delta_f_im"])
        dl = complex(r["Delta_re"], r["Delta_im"])
        diff = dl - complex(Df)
        o = off.get(key[0])
        rem = None if o is None else diff - o[0]
        rf = ref.get(key)
        if a.vs:
            v = vs.get(key)
            c = None if v is None else dl - complex(v["Delta_re"], v["Delta_im"])
            ch = "" if c is None else f"{fmt(c.real)}{fmt(c.imag)}i"
        else:
            ch = "" if rf is None else (f"{fmt(rf['change_re'])}{fmt(rf['change_im'])}i ({rf['status']}, max abs(F) {rf['maxF']:.1e}"
                                        + (", not converged)" if rf["maxF"] > 1e-7 else ")"))
        out.append(f"| {key[0]:.10g}{key[1]:+g}i{note} | {dl.real:.10f}{dl.imag:+.10f}i | {mp.nstr(Df.real, 10)}{'+' if Df.imag >= 0 else '-'}{mp.nstr(abs(Df.imag), 10)}i | "
                   f"{fmt(diff.real)}{fmt(diff.imag)}i | {'' if o is None else fmt(o[0])} | "
                   f"{'' if rem is None else fmt(rem.real) + fmt(rem.imag) + 'i'} |" + (f" {ch} |" if has else ""))
        rows.append((key, diff, rem, c if a.vs else None))
    # growth of the remainder at Re D = 10
    lines = []
    for name, sel in (("remainder", lambda r: r[2]), (a.vslabel, lambda r: r[3])):
        pts = [(r[0][1], abs(sel(r))) for r in rows if r[0][0] == 10.0 and sel(r) is not None]
        for (y0, e0), (y1, e1) in zip(pts, pts[1:]):
            lines.append(f"Im D {y0:g} to {y1:g}: abs({name}) {e0:.2e} to {e1:.2e}, local power {np.log(e1 / e0) / np.log(y1 / y0):.2f}")
    text = "\n".join(out) + "\n\n" + "\n".join(lines) + "\n"
    print(text)
    if a.md:
        open(a.md, "w").write(text)


if __name__ == "__main__":
    main()
