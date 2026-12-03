"""B2's start from a stored full solve (#1154, t5's step 0): form S's centre data p1(theta), c0(theta) and Delta of a #1098
ladder state (hp/form_s.py's layout: p1 the first M entries, c0 the next M, Delta the last; octo-double parts zh, zl,
z2..z7), resampled to B2's M 8 lanes by trigonometric interpolation, with the time origin shifted so that B2's phase
row (sum_i cos theta_i P_i = 0: no cos theta in P's fundamental) holds.

    python3 stored_start.py --state=STATE.npz --record=direct_s.jsonl [--M=8] --out=START.json

Prints the state's harmonics, the part B2's M lanes cannot hold (odd harmonics >= M + 1 of p1, even >= M of c0), and
writes X0 = (P_i = n^(1/2) p1(theta_i + phi0), c0(theta_i + phi0), Delta) with theta_i = pi i / M, n = D - 2. Exits 1
when the state's Delta differs from its record's by more than 1e-30.
"""
import json
import sys

import mpmath as mp
import numpy as np

DPS = 120


def opts(argv):
    return dict(a[2:].partition("=")[::2] for a in argv if a.startswith("--"))


def load(path):
    z = np.load(path, allow_pickle=False)
    parts = [z[k] for k in ("zh", "zl", "z2", "z3", "z4", "z5", "z6", "z7") if k in z.files]
    meta = json.loads(str(z["meta"]))
    vals = [sum((mp.mpf(float(p[i])) for p in parts), mp.mpf(0)) for i in range(len(parts[0]))]
    return vals, meta


def harmonics(f, Ms, odd):
    """coefficients (a_h, b_h) of f on the half grid theta_j = pi j / Ms, extended by f(theta + pi) = -f (odd) or +f"""
    N = 2 * Ms
    full = list(f) + [(-v if odd else v) for v in f]
    th = [mp.pi * j / Ms for j in range(N)]
    out = {}
    for h in range(0, Ms + 1):
        if (h % 2 == 1) != odd:
            continue
        a = sum(full[j] * mp.cos(h * th[j]) for j in range(N)) * 2 / N
        b = sum(full[j] * mp.sin(h * th[j]) for j in range(N)) * 2 / N
        if h == 0 or h == Ms:
            a, b = a / 2, mp.mpf(0)
        out[h] = (a, b)
    return out


def synth(H, t):
    return sum(a * mp.cos(h * t) + b * mp.sin(h * t) for h, (a, b) in H.items())


def main():
    o = opts(sys.argv[1:])
    mp.mp.dps = DPS
    z, meta = load(o["state"])
    Ms, D = int(meta["M"]), mp.mpf(meta["D_str"])
    n = D - 2
    rec = None
    for line in open(o["record"]):
        r = json.loads(line)
        if r.get("state") and o["state"].endswith(r["state"]):
            rec = r
    if rec is None:
        sys.exit("no record names %s" % o["state"])
    Dl = z[-1]
    dD = abs(Dl - mp.mpf(rec["Delta"]))
    print("D %s, M %d: state Delta %s; record Delta %s; difference %.1e (err_sum %.1e)" % (
        meta["D_str"], Ms, mp.nstr(Dl, 40), rec["Delta"], float(dD), rec.get("err_sum") or float("nan")))
    if dD > mp.mpf("1e-30"):
        sys.exit(1)
    p1, c0 = z[:Ms], z[Ms:2 * Ms]
    Hp, Hc = harmonics(p1, Ms, True), harmonics(c0, Ms, False)
    a1, b1 = Hp[1]
    phi0 = mp.atan2(-a1, b1)  # shifts theta so that P's fundamental is b sin theta with b > 0
    M = int(o.get("M", "8"))
    amp = {h: mp.sqrt(a * a + b * b) for h, (a, b) in Hp.items()}
    ampc = {h: mp.sqrt(a * a + b * b) for h, (a, b) in Hc.items()}
    tail_p = mp.sqrt(sum(amp[h] ** 2 for h in amp if h > M)) / amp[1]
    tail_c = mp.sqrt(sum(ampc[h] ** 2 for h in ampc if h >= M))
    print("p1's odd harmonics |c_h|/|c_1|: " + " ".join("%d:%.2e" % (h, float(amp[h] / amp[1])) for h in sorted(amp)
                                                         if h <= 21))
    print("c0's even harmonics |c_h|: " + " ".join("%d:%.2e" % (h, float(ampc[h])) for h in sorted(ampc) if h <= 20))
    print("phase shift phi0 %.6e (P's fundamental a1 %.3e, b1 %.3e)" % (float(phi0), float(a1), float(b1)))
    print("not held by M %d lanes: p1 harmonics >= %d, %.2e relative to the fundamental; c0 harmonics >= %d, %.2e" % (
        M, M + 1, float(tail_p), M, float(tail_c)))
    th = [mp.pi * i / M + phi0 for i in range(M)]
    P = [mp.sqrt(n) * synth(Hp, t) for t in th]
    C0 = [synth(Hc, t) for t in th]
    ph = sum(mp.cos(mp.pi * i / M) * P[i] for i in range(M))
    print("B2's phase row at the start: %.2e (P's scale %.3f)" % (float(ph), float(max(abs(v) for v in P))))
    out = dict(D_str=meta["D_str"], M_state=Ms, M=M, Delta_ladder=rec["Delta"], err_sum=rec.get("err_sum"),
               phi0=mp.nstr(phi0, 40), tail_p=float(tail_p), tail_c=float(tail_c),
               amp_p={str(h): float(amp[h]) for h in sorted(amp)}, amp_c={str(h): float(ampc[h]) for h in sorted(ampc)},
               X0=[mp.nstr(v, 100) for v in P + C0 + [Dl]], state=o["state"].split("/")[-1],
               state_blob=rec.get("state_blob"))
    json.dump(out, open(o["out"], "w"), indent=1)
    print("wrote %s" % o["out"])


if __name__ == "__main__":
    main()
