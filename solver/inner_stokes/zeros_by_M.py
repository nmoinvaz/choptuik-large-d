#!/usr/bin/env python3
"""The zero of the truncated M-harmonic inner problem by M, and r1 of a multiprecision record in hier.py's units.

    python3 zeros_by_M.py csv --m9=M9_zero.json [--out=data/zeros_by_M.csv]
        M = 1, 3, 5 from certify_M.HIER (double precision), M = 7 from proof/data/M7_zero_mp.json, M = 9 from --m9 (a
        proof/m7_wind.py tune record: its last p plus the full Newton step there).
        F_M = (C_M - i B_M) / 2, F_1 = A / (2i); ratio_F = |F_M / F_(M-2)| at the M zero; dA, dw: the
        shift from M - 2; kappa = d_M / d_(M-2) in A and w, g = |kappa_w| / ratio_F; limit = the value at M plus
        d_M kappa / (1 - kappa), the geometric estimator of proof/trunc_seq_M7.py.
    python3 zeros_by_M.py second --raw=DIR --m9=REC [--out=data/second_zeros_by_M.csv]
        the same table for the second zero, M = 3, 5, 7, 9. DIR is a clone of choptuik-large-d-raw: M = 3 from
        I1272-mac/m3_zero2.log (double precision), M = 5 from I1272-mac-mp/m5/zero.json, M = 7 from the last p_out of
        I1326-sprite-m7/zero7_r010.json; REC is the M = 9 record (its "zero"). No kappa, g or limit at M = 5: there
        is no second zero at M = 1. Exit 1 unless A and w at every M agree within 2e-9 with a solved (not grid) row
        of data/second_zero_by_M.csv; --mutate=start reads the M = 7 run's starting point and must fail. The command
        that wrote the stored table:
            python3 zeros_by_M.py second --raw=RAW --m9=RAW/I1326-macm3/z9/zero9_r010.json
    python3 zeros_by_M.py r1 --rec=R.json
        r1 of a proof/m7_wind.py tune record (its tuned manifold) or a m7_zero_mp.py run record (its last iteration),
        de-mixed and normalised as hier.demixed_multi does, at the record's path radius. A tune holds the raw inner
        jumps J_3.. at zero, hier the de-mixed ones; in r1 the two differ by about |K'_1 / K'_3| ~ 1e-5.
    python3 zeros_by_M.py check [--mutate=nodemix]
        the conversion against hier.demixed_multi on one double-precision integration at M = 3; exit 1 on FAIL.
    python3 zeros_by_M.py retune --rec=M7.json --rec=M9.json [--out=data/retune_by_M.csv] [--mutate=harmonic]
        how the lower harmonics move when the pair M is added at the M - 2 zero p_(M-2). Each record is a
        proof/m7_wind.py tune of the M model at p_(M-2). For nu = 3, 5, .., M - 2: dF_nu = F_nu (tuned M state) -
        F_nu (M - 2 zero), printed as dF_nu / F_M of the tuned M state (re, im, modulus). The M = 5 zero is
        certify_M.HIER[5] (double), the M = 7 zero proof/data/M7_zero_mp.json. The M = 7 moduli must match the
        double-precision solve of proof/B_tail_M7.md sections 2 and 8.1 to 0.01; exit 1 otherwise.
        --mutate=harmonic scales the M = 5 zero's B3 by 1.0001: must exit 1.
    python3 zeros_by_M.py delta --rec=.. --rec=.. [--out=data/delta_by_radius.csv] [--mutate=point]
        delta_(M-2)(p_(M-2)) = r1 of the M model at the M - 2 zero, from the same kind of tune records, by M and
        path radius, with |delta_7| / |delta_5| at each radius that has both. Exit 1 if a record is not tuned or not
        at its M - 2 zero; --mutate=point moves that zero by 1e-9 in A: must exit 1.
    Every record of retune and delta: the last H step is at most 1e-12 and (A, w) is the M - 2 zero's to 1e-12.
"""
import csv
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "proof"))
import inner_np as I  # noqa: E402


def normalised(x, J, r1, M, demix=True, NTH=64):
    """hier.demixed_multi's residual from the jumps J = {nu: J_nu, nu = 1, 3, .., M} at radius r1 and the unknowns x"""
    w = I.W0 * x[1]
    Fh = I.Fh_from(x, M)
    th = 2 * np.pi * np.arange(NTH) / NTH
    kk = np.fft.fftfreq(NTH, 1 / NTH)
    Fth = sum(v * np.exp(1j * mu * th) for mu, v in Fh.items()).real
    F2h = np.fft.fft(Fth ** 2) / NTH
    Pi = np.real(np.fft.ifft(np.where(kk != 0, F2h / (1j * kk + (kk == 0)), 0)) * NTH) / w
    Jth = sum(v * np.exp(1j * nu * th) - np.conj(v) * np.exp(-1j * nu * th) for nu, v in J.items())
    q = np.fft.fft(Jth * np.exp(-Pi if demix else 0 * Pi)) / NTH
    lsc = 1 / (2 * r1 * r1) - 2 * I.F2mean(Fh) * np.log(r1)
    out = []
    for nu in range(1, M + 1, 2):
        z = q[nu] * r1 ** (2j * nu * w) * np.exp(lsc - np.log(2 * np.pi * abs(I.Kp(1j * nu * w))))
        out.append(z)
    return out


def mid(s):
    """the midpoint of an arb string"""
    return float(s.strip("[]").split("+/-")[0] or 0)


def record(path):
    """(x, {nu: J_nu}, radius, M) of a tune record or of a run record's last iteration. A tune record gives the value
    on the tuned manifold: J_1 = its r1 (g_o + Dg_oH sH), J_nu = 0 above, x = its last p plus the H step sH."""
    with open(path) as fh:
        d = json.load(fh)
    M = d["M"]
    if "r1" in d:
        x = [float(p) + mid(s) for p, s in zip(d["p_final"], d["sH"])]
        J = {nu: 0j for nu in range(1, M + 1, 2)}
        J[1] = mid(d["r1"][0]) + 1j * mid(d["r1"][1])
    else:
        h = d["history"][-1]
        x = [float(v) for v in h["p_in"]]
        J = {nu: mid(h["g"][nu - 1]) + 1j * mid(h["g"][nu]) for nu in range(1, M + 1, 2)}
    return x, J, float(d["path"][2]), M


def harmonic(z, nu):
    return z[0] / 2j if nu == 1 else (z[2 * ((nu - 3) // 2) + 3] - 1j * z[2 * ((nu - 3) // 2) + 2]) / 2


def mp_zero(M, path):
    """(M, p, source) of a multiprecision record: a m7_wind tune (its last p plus the full Newton step there) or a
    m7_zero_mp run record (its zero, or its last p_out)"""
    with open(path) as fh:
        d = json.load(fh)
    assert d["M"] == M if "M" in d else M == 7, f"{path}: not an M = {M} record"
    if d.get("kind") == "m7_wind tune":
        assert d["status"] == "converged", f"{path}: the tune is {d['status']}"
        z = [mid(p) + mid(s) for p, s in zip(d["p_final"], d["history"][-1]["full_step"])]
    else:
        z = d["zero"] if "zero" in d else d["history"][-1]["p_out"]
    return M, z, f"multiprecision, rho {d['path'][2]}"


def rows_of(zeros):
    out, prev, d_prev = [], None, None
    for M, z, src in zeros:
        x = [float(v) for v in z]
        F = abs(harmonic(x, M))
        r = {"M": M, "A": repr(x[0]), "w_over_winf": repr(x[1]), "dA": "", "dw": "", "abs_F_M": f"{F:.6e}",
             "ratio_F": "" if M == 1 else f"{F / abs(harmonic(x, M - 2)):.6f}",
             "kappa_A": "", "kappa_w": "", "g": "", "limit_A": "", "limit_w": "", "source": src}
        if prev:
            d = [x[0] - prev[0][0], x[1] - prev[0][1]]
            r["dA"], r["dw"] = f"{d[0]:.6e}", f"{d[1]:.6e}"
            if d_prev:
                kA, kw = d[0] / d_prev[0], d[1] / d_prev[1]
                r["kappa_A"], r["kappa_w"] = f"{kA:.6f}", f"{kw:.6f}"
                r["g"] = f"{abs(kw) / (F / abs(harmonic(x, M - 2))):.4f}"
                r["limit_A"] = f"{x[0] + d[0] * kA / (1 - kA):.8f}"
                r["limit_w"] = f"{x[1] + d[1] * kw / (1 - kw):.8f}"
            d_prev = d
        out.append(r)
        prev = (x, F)
    return out


def table(m9):
    import certify_M as CM
    zeros = [(M, CM.HIER[M][0], "certify_M.HIER (double)") for M in (1, 3, 5)]
    zeros.append(mp_zero(7, os.path.join(HERE, "..", "proof", "data", "M7_zero_mp.json")))
    zeros.append(mp_zero(9, m9))
    return rows_of(zeros)


def second_table(raw, m9, start=False):
    with open(os.path.join(raw, "I1272-mac", "m3_zero2.log")) as fh:
        log = fh.read()
    x3 = re.findall(r"x \[([^\]]*)\]", log[:log.index("ZERO M 3:")])[-1].split(",")
    zeros = [(3, x3, "hier.py full solve (double)"), mp_zero(5, os.path.join(raw, "I1272-mac-mp", "m5", "zero.json"))]
    with open(os.path.join(raw, "I1326-sprite-m7", "zero7_r010.json")) as fh:
        d = json.load(fh)
    # the record's "zero" is one iteration older than its last p_out, which holds the zero
    z7 = d["history"][0]["p_in"] if start else d["history"][-1]["p_out"]
    zeros.append((7, z7, f"multiprecision, rho {d['path'][2]}"))
    zeros.append(mp_zero(9, m9))
    return rows_of(zeros)


def lower_zero(M):
    """p of the M - 2 zero, the point where delta_(M-2) and the re-tuning by the pair M are read"""
    if M == 7:
        import certify_M as CM
        return [float(v) for v in CM.HIER[5][0]]
    assert M == 9, f"no lower zero for M = {M}"
    with open(os.path.join(HERE, "..", "proof", "data", "M7_zero_mp.json")) as fh:
        return [mid(v) for v in json.load(fh)["zero"]]


def at_lower_zero(path, shift=0.0):
    """record(path), required to be tuned and at its M - 2 zero"""
    x, J, rho, M = record(path)
    with open(path) as fh:
        step = max(abs(mid(s)) for s in json.load(fh)["sH"])
    low = lower_zero(M)
    low[0] += shift
    off = max(abs(x[0] - low[0]), abs(x[1] - low[1]))
    if step > 1e-12 or off > 1e-12:
        raise SystemExit(f"FAIL {os.path.basename(path)}: H step {step:.1e}, (A, w) off the M - 2 zero by {off:.1e}")
    return x, J, rho, M, low


# |dF_3| / |F_7| and |dF_5| / |F_7| of the double-precision solve (proof/B_tail_M7.md sections 2, 8.1)
DOUBLE = {3: abs(-4.2 + 2.7j) * 1e-5 / abs(0.000175 + 0.000045j),
          5: abs(1.2 + 1.6j) * 1e-5 / abs(0.000175 + 0.000045j)}


def retune(recs, scale):
    rows, bad = [], []
    for path in recs:
        x, _, rho, M, low = at_lower_zero(path)
        if M == 7:
            low[2] *= scale
        top = harmonic(x, M)
        for nu in range(3, M - 1, 2):
            v = (harmonic(x, nu) - harmonic(low, nu)) / top
            rows.append({"M": M, "rho": rho, "nu": nu, "ratio_re": f"{v.real:+.6f}", "ratio_im": f"{v.imag:+.6f}",
                         "ratio": f"{abs(v):.4f}", "abs_F_M": f"{abs(top):.6e}"})
            if M == 7 and abs(abs(v) - DOUBLE[nu]) > 0.01:
                bad.append(f"M = 7, nu = {nu}: {abs(v):.4f} against {DOUBLE[nu]:.4f} of the double-precision solve")
    return rows, bad


def delta(recs, shift):
    rows = []
    for path in recs:
        x, J, rho, M, _ = at_lower_zero(path, shift)
        z = normalised(x, J, rho, M)[0]
        rows.append({"M": M, "increment": f"delta_{M - 2}", "rho": rho, "re": f"{z.real:+.6e}",
                     "im": f"{z.imag:+.6e}", "abs": f"{abs(z):.6e}", "abs_over_delta_5": ""})
    rows.sort(key=lambda r: (-r["rho"], r["M"]))
    base = {r["rho"]: float(r["abs"]) for r in rows if r["M"] == 7}
    for r in rows:
        if r["M"] == 9 and r["rho"] in base:
            r["abs_over_delta_5"] = f"{float(r['abs']) / base[r['rho']]:.6f}"
    return rows


def write(rows, out):
    with open(out, "w", newline="") as fh:
        wr = csv.DictWriter(fh, rows[0].keys(), lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows)
    with open(out) as fh:
        print(fh.read(), end="")


def stored(rows):
    """each row of the second zero's table against the solved rows of second_zero_by_M.csv; the number that differ"""
    with open(os.path.join(HERE, "data", "second_zero_by_M.csv")) as fh:
        ref = [r for r in csv.DictReader(fh) if r["zero"] == "second" and not r["method"].startswith("grid")]
    bad = 0
    for r in rows:
        d = [max(abs(float(q[k]) - float(r[k])) for k in ("A", "w_over_winf")) for q in ref if q["M"] == str(r["M"])]
        ok = bool(d) and min(d) <= 2e-9
        bad += not ok
        print(f"M = {r['M']} against second_zero_by_M.csv: {min(d):.1e}" if d else f"M = {r['M']}: no stored row",
              "PASS" if ok else "FAIL")
    return bad


def check(demix):
    import hier
    x, r1, M = [2.72, 1.01, 0.14, 0.011], 0.15, 3
    ref = hier.demixed_multi(x, M, [r1])[r1]
    m = I.Inner(M, I.W0 * x[1], I.Fh_from(x, M), True)
    Jd = m.jumps((r1,))[0][r1]
    z = normalised(x, {nu: Jd[nu + m.L] for nu in range(1, M + 1, 2)}, r1, M, demix=demix)
    got = np.array([c for v in z for c in (v.real, v.imag)])
    err = np.max(np.abs(got - ref)) / np.max(np.abs(ref))
    ok = err < 1e-6
    print(f"normalised vs hier.demixed_multi (M = 3, r1 {r1}): {err:.1e} {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    o = dict((a[2:].split("=", 1) + [""])[:2] for a in sys.argv[2:])
    recs = [a[6:] for a in sys.argv[2:] if a.startswith("--rec=")]
    if cmd == "retune":
        if o.get("mutate", "harmonic") != "harmonic":
            raise SystemExit("--mutate=harmonic is the only mutation")
        rows, bad = retune(recs, 1.0001 if "mutate" in o else 1.0)
        for line in bad:
            print("FAIL", line)
        if bad:
            return 1
        write(rows, o.get("out", os.path.join(HERE, "data", "retune_by_M.csv")))
        return 0
    if cmd == "delta":
        if o.get("mutate", "point") != "point":
            raise SystemExit("--mutate=point is the only mutation")
        write(delta(recs, 1e-9 if "mutate" in o else 0.0), o.get("out", os.path.join(HERE, "data", "delta_by_radius.csv")))
        return 0
    if cmd == "check":
        if o.get("mutate", "nodemix") != "nodemix":
            raise SystemExit("--mutate=nodemix is the only mutation")
        return check("mutate" not in o)
    if cmd == "r1":
        x, J, r1, M = record(o["rec"])
        z = normalised(x, J, r1, M)
        print(f"M = {M}, radius {r1}, A {x[0]!r}, w/w_inf {x[1]!r}")
        for nu, v in zip(range(1, M + 1, 2), z):
            print(f"  r_{nu} = {v.real:+.6e} {v.imag:+.6e}i  |r_{nu}| = {abs(v):.6e}")
        return 0
    if cmd == "csv":
        write(table(o["m9"]), o.get("out", os.path.join(HERE, "data", "zeros_by_M.csv")))
        return 0
    if cmd == "second":
        if o.get("mutate", "start") != "start":
            raise SystemExit("--mutate=start is the only mutation")
        rows = second_table(o["raw"], o["m9"], start="mutate" in o)
        if "mutate" not in o:
            write(rows, o.get("out", os.path.join(HERE, "data", "second_zeros_by_M.csv")))
        return 1 if stored(rows) else 0
    raise SystemExit("csv, second, r1, retune, delta or check")


if __name__ == "__main__":
    sys.exit(main())
