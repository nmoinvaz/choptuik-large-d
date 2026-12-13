"""Table of the selected r^(n)(gamma) and map of the odd-n conjecture of Buckmaster, Cao-Labora, Gomez-Serrano
(arXiv:2301.10101, Sec. 3 and its footnote 1: the three claims below "for all gamma > 1 and every odd n").

r_j(gamma) is the resonance k(r_j) = j of the eigenvalue ratio k at the sonic point P_s (BCG25 eq. (2.1)). For r in
(r_n, r_{n+1}) the claims are: (1) the branch left of P_s tends to P_inf; (2) at r = r_n + eps the branch right of P_s
meets D_W = 0; (3) at r = r_{n+1} - eps it meets D_Z = 0. A switch from D_W to D_Z inside the interval is then
r^(n)(gamma). shoot_mp.py does the shooting (order-p Taylor method on the analytic slow manifold of P_s).

Modes (every mode appends one json line per item to --out and skips items already there; --tmax stops starting new
items after that many seconds; --shard i/N takes the items with index % N == i):
  selftest                    the agreement rule passes a consistent pair and fails shifted ones
  check                       planted controls: the review's resonances (gamma = 5/3 closed forms, the pilot's gamma = 7/5
                              list), sonic residuals. Exit 1 on a failure. --mutate=alpha must fail.
  table  --gammas --ns        r^(n)(gamma) at two precisions A and B (B starts from A's bracket padded by 4 widths)
  map    --gammas --ns        claims (1)-(3) on a grid in each (r_n, r_{n+1}), both half-branches
  report --out ... --out ...  print the tables from the json lines; a later file replaces an earlier entry that is not OK.
                              Exit 1 if an entry is not OK. --csv=FILE also writes the table entries (data/implosion_rn.csv).
  --strong                    table: A at dps 36 and B at dps 44, for entries where dps 32 and 40 disagree
Run from this directory under `nice -n 10 python3 -I implosion_table.py ...`."""
import sys, os, time, json, argparse
_argv = sys.argv
sys.argv = sys.argv[:1]                      # shoot_mp reads its own arguments at import when given 8 or more
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import shoot_mp as s
sys.argv = _argv
import mpmath as mp
from fractions import Fraction

MUT = False
# A: its step tolerance 10^-(dps-4) = 1e-28 is far below its bracket width 1e-26, so A's bracket is meaningful;
# B starts from A's bracket padded by 4 widths. A at dps 30 with tol 1e-24 was not enough (B fell 6e-27 outside A at
# gamma 3, n = 7), and A at dps 32 left B 4e-28 to 6e-28 outside A at gamma 2 and 3, n = 9: --strong uses A dps 36, B dps 44.
CFG = {"A": dict(dps=32, p=26, tol="1e-26", nt0=20), "B": dict(dps=40, p=32, tol="1e-32", nt0=30)}
MAP_LEFT = (0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99)
MAP_EPS = (0.01, 0.02, 0.05)
# the pilot's r_j(7/5), j = 2..12, and r*(7/5): harmony-mac/implosion/kres_planted.log (numeric Jacobian, 50 digits)
PILOT_75 = {2: "1.034210797210342108181121", 3: "1.070374378675834393936063", 4: "1.094974963188878288595314",
            5: "1.111900086191899177148834", 6: "1.124064439344963857725882", 7: "1.133166815190844531464624",
            8: "1.140208448655939460936351", 9: "1.145805447918087535826562", 10: "1.150354053558246660500958",
            11: "1.154119355298839602184102", 12: "1.157284855404668883677416"}
PILOT_75_RSTAR = "1.190983005625052575897707"


def conf(g_s, which, n):
    c = CFG[which]
    s.configure(g_s, c["dps"], c["p"], c["nt0"] + 10*n, MUT)


def rstar(g):
    """BCG25 eq. (1.16): the r where the eigenvalues at P_s stop being real."""
    if g < mp.mpf(5)/3:
        return 2/(mp.sqrt(2)*mp.sqrt(1/(g - 1)) + 1)**2 + 1
    return (3*g - 1)/(2 + mp.sqrt(3)*(g - 1))


def sonic_residuals(r):
    """N_Z and D_Z at P_s(r): both must vanish there."""
    W, Z = s.P_s(r)
    return -(r + s.aZ*W + s.bZ*Z)*Z + s.al/2*W**2, 1 + s.cZw*W + s.cZz*Z


def kk(r):
    """k(r) = larger/smaller eigenvalue of the Jacobian of F = (N_W D_Z, N_Z D_W) at P_s (D_Z = N_Z = 0 there, so
    d(N_W D_Z) = N_W dD_Z and d(N_Z D_W) = D_W dN_Z). None where the eigenvalues are complex."""
    W, Z = s.P_s(r)
    nw = -(r + s.aW*W + s.bW*Z)*W + s.al/2*Z**2
    dw = 1 + s.cWw*W + s.cWz*Z
    a, b = nw*s.cZw, nw*s.cZz
    c, d = dw*(-s.aZ*Z + s.al*W), dw*(-(r + s.aZ*W + 2*s.bZ*Z))
    tr, det = a + d, a*d - b*c
    disc = tr*tr - 4*det
    if mp.im(disc) != 0 or mp.re(disc) < 0 or mp.im(W) != 0 or mp.im(Z) != 0:
        return None
    sq = mp.sqrt(disc)
    l1, l2 = (tr + sq)/2, (tr - sq)/2
    if abs(l1) < abs(l2):
        l1, l2 = l2, l1
    return l1/l2


def resonance(g, j):
    """r_j: k(r_j) = j, bisection on (1, r*) where k increases (BCG25 Lemma 2.1)."""
    lo, hi = 1 + mp.mpf(10)**-12, rstar(g) - mp.mpf(10)**-15
    khi = kk(hi)
    assert khi is not None and khi > j, f"k(r* - 1e-15) = {khi} does not exceed {j}"
    for _ in range(int(mp.mp.dps*3.4) + 12):
        mid = (lo + hi)/2
        k = kk(mid)
        if k is None or k >= j:
            hi = mid
        else:
            lo = mid
    return (lo + hi)/2


def resonances(g_s, jmax, dps=40):
    s.configure(g_s, dps, 24, 40, MUT)
    return {j: resonance(s.gam, j) for j in range(2, jmax + 1)}


def classify(r, side, maxsteps=6000):
    return s.run(r, side, maxsteps=maxsteps)[0]


def bisect(lo, hi, tol, clo, chi, side=1):
    n = 0
    while hi - lo > tol:
        mid = (lo + hi)/2
        t = classify(mid, side, maxsteps=20000)
        n += 1
        if t == clo:
            lo = mid
        elif t == chi:
            hi = mid
        else:
            raise RuntimeError(f"undecided {t} at {mp.nstr(mid, 40)}")
    return lo, hi, n


def common_decimals(vals, dmax=60):
    """Largest d such that every value rounds to the same decimal with d digits after the point, and that decimal."""
    best = None
    for d in range(1, dmax):
        q = {int(mp.nint(v*mp.mpf(10)**d)) for v in vals}
        if len(q) != 1:
            break
        best = (d, q.pop())
    if best is None:
        return 0, None
    d, q = best
    t = str(q).rjust(d + 1, "0")
    return d, t[:-d] + "." + t[-d:]


def fmt(x, d):
    return mp.nstr(x, d)


def evaluate(rec):
    """Agreement of the two precisions, from the stored brackets of a table record (updates and returns it).
    B must lie inside A. A's bracket is trusted only to A's own step tolerance dA = 10^-(dps_A - 4), so the quoted
    digits are those on which A widened by dA and B (all four ends) round to the same decimal. B_in_A_widened, B
    inside A widened by dA, is kept for the record."""
    mp.mp.dps = 50
    dA = mp.mpf(10)**-(rec["A"]["dps"] - 4)
    a0, a1, b0, b1 = (mp.mpf(rec[k][j]) for k in "AB" for j in ("lo", "hi"))
    rec["B_in_A"] = bool(a0 <= b0 and b1 <= a1)
    rec["B_in_A_widened"] = bool(a0 - dA <= b0 and b1 <= a1 + dA)
    rec["B_outside_A"] = mp.nstr(max(a0 - b0, b1 - a1, 0), 3)
    d, q = common_decimals([a0 - dA, a1 + dA, b0, b1])
    rec["quoted_decimals"], rec["quoted"] = d, q
    dB, qB = common_decimals([b0, b1])
    rec["B_decimals"], rec["B_value"] = dB, qB
    rec["status"] = "OK" if rec["B_in_A"] and d >= 20 else "DISAGREE"
    return rec


def selftest():
    """evaluate() must pass a consistent pair and fail pairs that disagree or leave too few digits."""
    mp.mp.dps = 50
    c, w = mp.mpf("1.0794043933145569197958924"), mp.mpf("5e-27")

    def rec(a_lo, a_hi, b_lo, b_hi):
        s_ = lambda x: mp.nstr(x, 45)
        return {"A": {"dps": 32, "lo": s_(a_lo), "hi": s_(a_hi)}, "B": {"dps": 40, "lo": s_(b_lo), "hi": s_(b_hi)}}

    fails = 0
    cases = [("B inside A", rec(c, c + w, c + w/5, c + w/5 + mp.mpf("1e-32")), "OK"),
             ("B 5e-29 above A's top (inside A's step tolerance 1e-28)", rec(c, c + w, c + w + mp.mpf("5e-29"), c + w + mp.mpf("6e-29")), "DISAGREE"),
             ("B 1e-26 above A's top", rec(c, c + w, c + w + mp.mpf("1e-26"), c + w + mp.mpf("1.1e-26")), "DISAGREE"),
             ("B 3e-28 below A's bottom", rec(c, c + w, c - mp.mpf("3e-28"), c - mp.mpf("2.9e-28")), "DISAGREE"),
             ("A 1e-18 wide: fewer than 20 digits", rec(c, c + mp.mpf("1e-18"), c + mp.mpf("1e-19"), c + mp.mpf("1.1e-19")), "DISAGREE")]
    for label, r, want in cases:
        got = evaluate(r)["status"]
        fails += got != want
        print(f"  {label}: {got} (expected {want})")
    print("SELFTEST", "PASS" if fails == 0 else f"FAIL ({fails})")
    return fails


def table_item(g_s, n, ngrid=12):
    out = {"mode": "table", "gamma": g_s, "n": n, "mutate": MUT}
    t0 = time.time()
    res = resonances(g_s, n + 1)
    rn, rn1 = res[n], res[n + 1]
    out["r_n"], out["r_n1"] = fmt(rn, 40), fmt(rn1, 40)
    # A: grid, then bisection on the first D_W -> D_Z switch
    conf(g_s, "A", n)
    grid = [rn + (rn1 - rn)*mp.mpf(i)/(ngrid + 1) for i in range(1, ngrid + 1)]
    outs = [classify(r, 1) for r in grid]
    out["grid_frac"] = [f"{i}/{ngrid + 1}" for i in range(1, ngrid + 1)]
    out["grid_right"] = outs
    sw = [i for i in range(ngrid - 1) if outs[i] == "D_W" and outs[i + 1] == "D_Z"]
    other = sum(1 for u, v in zip(outs, outs[1:]) if u != v)
    out["switches"] = other
    if len(sw) != 1 or other != 1:
        out["status"] = "NO_UNIQUE_SWITCH"
        out["secs"] = time.time() - t0
        return out
    i = sw[0]
    lo, hi = grid[i], grid[i + 1]
    tolA = mp.mpf(CFG["A"]["tol"])
    loA, hiA, itA = bisect(lo, hi, tolA, "D_W", "D_Z")
    out["A"] = dict(CFG["A"], NT=s.NT, lo=fmt(loA, 36), hi=fmt(hiA, 36), width=fmt(hiA - loA, 3), its=itA,
                    secs=time.time() - t0)
    # B: its own configuration; starts from A's bracket padded by 4 widths and must reproduce both end classes
    tB = time.time()
    loA_s, hiA_s = fmt(loA, 36), fmt(hiA, 36)
    conf(g_s, "B", n)
    wA = mp.mpf(hiA_s) - mp.mpf(loA_s)
    loB0, hiB0 = mp.mpf(loA_s) - 4*wA, mp.mpf(hiA_s) + 4*wA
    cl, ch = classify(loB0, 1, 20000), classify(hiB0, 1, 20000)
    out["B_ends"] = [cl, ch]
    if (cl, ch) != ("D_W", "D_Z"):
        out["status"] = "B_ENDS_DISAGREE"
        out["secs"] = time.time() - t0
        return out
    loB, hiB, itB = bisect(loB0, hiB0, mp.mpf(CFG["B"]["tol"]), "D_W", "D_Z")
    out["B"] = dict(CFG["B"], NT=s.NT, lo=fmt(loB, 40), hi=fmt(hiB, 40), width=fmt(hiB - loB, 3), its=itB,
                    secs=time.time() - tB)
    evaluate(out)
    out["secs"] = time.time() - t0
    return out


def map_item(g_s, n):
    out = {"mode": "map", "gamma": g_s, "n": n, "mutate": MUT}
    t0 = time.time()
    res = resonances(g_s, n + 1)
    rn, rn1 = res[n], res[n + 1]
    out["r_n"], out["r_n1"] = fmt(rn, 40), fmt(rn1, 40)
    conf(g_s, "A", n)
    at = lambda f: rn + (rn1 - rn)*mp.mpf(f)
    out["left_frac"] = list(MAP_LEFT)
    out["left"] = [classify(at(f), -1, 4000) for f in MAP_LEFT]
    out["eps"] = list(MAP_EPS)
    out["right_lo"] = [classify(at(f), 1) for f in MAP_EPS]
    out["right_hi"] = [classify(at(1 - f), 1) for f in MAP_EPS]
    out["claim1"] = all(x == "P_inf" for x in out["left"])
    out["claim2"] = all(x == "D_W" for x in out["right_lo"])
    out["claim3"] = all(x == "D_Z" for x in out["right_hi"])
    out["secs"] = time.time() - t0
    return out


def run_items(items, fn, a):
    done = set()
    if os.path.exists(a.out):
        for line in open(a.out):
            r = json.loads(line)
            done.add((r["mode"], r["gamma"], r["n"], r["mutate"]))
    t0 = time.time()
    bad = 0
    for idx, (g_s, n) in enumerate(items):
        if a.shard and idx % a.shard[1] != a.shard[0]:
            continue
        if (a.mode, g_s, n, MUT) in done:
            continue
        if time.time() - t0 > a.tmax:
            print(f"tmax reached, stopping before gamma {g_s} n {n}", flush=True)
            break
        r = fn(g_s, n)
        with open(a.out, "a") as f:
            f.write(json.dumps(r) + "\n")
        brief = {k: r.get(k) for k in ("status", "quoted", "quoted_decimals", "B_in_A", "B_in_A_widened", "claim1", "claim2", "claim3")
                 if k in r}
        print(f"{a.mode} gamma {g_s} n {n}: {brief} [{r['secs']:.0f} s]", flush=True)
        bad += a.mode == "table" and r["status"] != "OK"
    if bad:
        print(f"{bad} table entries not OK", flush=True)
        sys.exit(1)


def check():
    """Planted controls. Returns the number of failures; an exception in a control counts as a failure."""
    fails = [0]
    ten = mp.mpf(10)
    mp.mp.dps = 40

    def verdict(label, fn):
        try:
            ok, text = fn()
        except Exception as ex:                      # a mutated model can leave the real-eigenvalue range
            ok, text = False, f"{type(ex).__name__}: {ex}"
        fails[0] += not ok
        print(f"  {label}: {text}  {'ok' if ok else 'FAIL'}")

    def closed_form():
        s.configure("5/3", 40, 24, 40, MUT)
        e = max(abs(kk(r) - (r - 2 - mp.sqrt(2*r - 2))/(r - 2 + mp.sqrt(2*r - 2)))
                for r in map(mp.mpf, ("1.02", "1.08", "1.12", "1.2")))
        return e < ten**-30, f"max |k - closed form| over 4 values of r = {mp.nstr(e, 3)}"

    verdict("gamma 5/3, k(r) of the review", closed_form)
    planted = {2: 11 - 3*mp.sqrt(11), 3: 6 - 2*mp.sqrt(6), 4: (43 - 5*mp.sqrt(43))/9}
    for j, rj in planted.items():
        def one(j=j, rj=rj):
            s.configure("5/3", 40, 24, 40, MUT)
            got = resonance(s.gam, j)
            d = abs(got - rj)
            return d < ten**-30, f"computed {mp.nstr(got, 25)} review {mp.nstr(rj, 25)} diff {mp.nstr(d, 3)}"
        verdict(f"r_{j}(5/3)", one)

    def pilot_list():
        s.configure("7/5", 40, 24, 40, MUT)
        worst = max(abs(resonance(s.gam, j) - mp.mpf(v)) for j, v in PILOT_75.items())
        return worst < ten**-23, f"max |r_j - pilot's r_j|, j = 2..12: {mp.nstr(worst, 3)}"

    verdict("gamma 7/5 resonances vs the pilot's list", pilot_list)

    def rstar_75():
        s.configure("7/5", 40, 24, 40, MUT)
        d = abs(rstar(s.gam) - mp.mpf(PILOT_75_RSTAR))
        return d < ten**-23, f"r*(7/5) from (1.16) vs pilot: {mp.nstr(d, 3)}"

    verdict("r*(7/5)", rstar_75)

    def sonic():
        worst = mp.mpf(0)
        for g_s in ("6/5", "4/3", "7/5", "3/2", "5/3", "2", "3"):
            s.configure(g_s, 40, 24, 40, MUT)
            for f in ("0.1", "0.5", "0.9"):
                r = 1 + (rstar(s.gam) - 1)*mp.mpf(f)
                worst = max(worst, *(abs(x) for x in sonic_residuals(r)))
        return worst < ten**-35, f"max |N_Z|, |D_Z| at P_s over 7 gamma x 3 r: {mp.nstr(worst, 3)}"

    verdict("P_s is a sonic point", sonic)

    def monotone():
        bad = []
        for g_s in ("11/10", "6/5", "4/3", "7/5", "3/2", "5/3", "2", "3", "5"):
            s.configure(g_s, 40, 24, 40, MUT)
            rs = [1 + (rstar(s.gam) - 1)*mp.mpf(i)/200 for i in range(1, 200)]
            ks = [kk(r) for r in rs]
            if not (all(k is not None for k in ks) and all(u < v for u, v in zip(ks, ks[1:]))):
                bad.append(g_s)
        return not bad, "k(r) real and increasing on 199 points of (1, r*) for the 9 gamma of the map" + (f", not at {bad}" if bad else "")

    verdict("monotone k", monotone)
    print("PLANTED", "PASS" if fails[0] == 0 else f"FAIL ({fails[0]})")
    return fails[0]


def parse_fracs(x):
    return [t.strip() for t in x.split(",") if t.strip()]


def left_code(r):
    """P: every left-branch grid point goes to P_inf; Z or W: every one meets D_Z or D_W first; x: mixed."""
    kinds = set(r["left"])
    c = {"P_inf": "P", "D_Z": "Z", "D_W": "W"}.get(next(iter(kinds)), "?") if len(kinds) == 1 else "x"
    return c + ("" if r["claim2"] and r["claim3"] else "!")


def final_table(paths):
    """Table records of the json files, re-evaluated; a later file replaces an earlier entry that is not OK (a rerun
    with --strong). Returns (records, replaced) with replaced = [((gamma, n), B_outside_A of the dropped record)]."""
    rows = [json.loads(l) for p in paths for l in open(p)]
    by, replaced = {}, []
    for r in rows:
        if r["mode"] != "table" or r["mutate"]:
            continue
        if "B" in r:
            evaluate(r)
        k = (r["gamma"], r["n"])
        if k in by and by[k]["status"] != "OK":
            replaced.append((k, by[k].get("B_outside_A", by[k]["status"])))
        elif k in by:
            continue
        by[k] = r
    return list(by.values()), replaced


def report(paths, csv_out=None):
    """Print the tables, and with csv_out write the table entries (gamma, n, interval, quoted value, digits and the two
    precisions) to that file; returns the number of table entries that are not OK (the exit code is 1 if any)."""
    rows = [json.loads(l) for p in paths for l in open(p)]
    tab, replaced = final_table(paths)
    if csv_out:
        with open(csv_out, "w") as f:
            f.write("gamma,n,r_n,r_n1,r,digits,A_dps,B_dps,status\n")
            for r in sorted(tab, key=lambda r: (Fraction(r["gamma"]), r["n"])):
                f.write(f"{r['gamma']},{r['n']},{r['r_n']},{r['r_n1']},{r.get('quoted', '')},{r.get('quoted_decimals', '')},"
                        f"{r['A']['dps'] if 'A' in r else ''},{r['B']['dps'] if 'B' in r else ''},{r['status']}\n")
    print("| gamma | n | (r_n, r_n+1) | r^(n)(gamma) | digits | B in A | status | s |")
    print("|---|---|---|---|---|---|---|---|")
    for r in sorted(tab, key=lambda r: (Fraction(r["gamma"]), r["n"])):
        iv = f"({r['r_n'][:9]}, {r['r_n1'][:9]})"
        print(f"| {r['gamma']} | {r['n']} | {iv} | {r.get('quoted', '')} | {r.get('quoted_decimals', '')} | "
              f"{r.get('B_in_A', '')} | {r['status']} | {r['secs']:.0f} |")
    mp_ = [r for r in rows if r["mode"] == "map" and not r["mutate"]]
    if mp_:
        ns = sorted({r["n"] for r in mp_})
        print()
        print("| gamma | " + " | ".join(f"n = {n}" for n in ns) + " |")
        print("|---|" + "---|"*len(ns))
        for g in sorted({r["gamma"] for r in mp_}, key=Fraction):
            cells = {r["n"]: left_code(r) for r in mp_ if r["gamma"] == g}
            print(f"| {g} | " + " | ".join(cells.get(n, "") for n in ns) + " |")
        print()
        print("| gamma | n | claim 1 (left to P_inf) | claim 2 (D_W) | claim 3 (D_Z) |")
        print("|---|---|---|---|---|")
        for r in sorted(mp_, key=lambda r: (Fraction(r["gamma"]), r["n"])):
            c1 = f"{sum(x == 'P_inf' for x in r['left'])}/{len(r['left'])}"
            c2 = f"{sum(x == 'D_W' for x in r['right_lo'])}/{len(r['right_lo'])}"
            c3 = f"{sum(x == 'D_Z' for x in r['right_hi'])}/{len(r['right_hi'])}"
            print(f"| {r['gamma']} | {r['n']} | {c1} | {c2} | {c3} |")
    notok = [r for r in tab if r["status"] != "OK"]
    strict = [r for r in tab if "B" in r and not r["B_in_A"]]
    print()
    print(f"SUMMARY records replaced by a later file (B outside A): {replaced}")
    print(f"SUMMARY table entries {len(tab)}, OK {len(tab) - len(notok)}, not OK {len(notok)}, "
          f"B outside A strictly {len(strict)} {[(r['gamma'], r['n'], r['B_outside_A']) for r in strict]}")
    if mp_:
        odd = [r for r in mp_ if r["n"] % 2 == 1]
        ev = [r for r in mp_ if r["n"] % 2 == 0]
        print(f"SUMMARY map cells {len(mp_)}: claim 1 holds in {sum(r['claim1'] for r in odd)}/{len(odd)} odd-n cells "
              f"and {sum(r['claim1'] for r in ev)}/{len(ev)} even-n cells; claim 2 in {sum(r['claim2'] for r in mp_)}/"
              f"{len(mp_)}, claim 3 in {sum(r['claim3'] for r in mp_)}/{len(mp_)}")
    return len(notok)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["check", "table", "map", "report", "selftest"])
    ap.add_argument("--gammas", default="7/5")
    ap.add_argument("--ns", default="3")
    ap.add_argument("--out", action="append")
    ap.add_argument("--tmax", type=float, default=900)
    ap.add_argument("--shard", default=None, help="i/N")
    ap.add_argument("--mutate", default=None)
    ap.add_argument("--strong", action="store_true", help="A dps 36 (step tolerance 1e-32), B dps 44")
    ap.add_argument("--csv", default=None, help="report: also write the table entries to this CSV file")
    a = ap.parse_args()
    MUT = a.mutate == "alpha"
    if a.strong:
        CFG["A"] = dict(dps=36, p=28, tol="1e-26", nt0=20)
        CFG["B"] = dict(dps=44, p=34, tol="1e-34", nt0=30)
    if a.mode == "report":
        sys.exit(1 if report(a.out, a.csv) else 0)
    if a.mode == "check":
        sys.exit(1 if check() else 0)
    if a.mode == "selftest":
        sys.exit(1 if selftest() else 0)
    a.shard = tuple(int(x) for x in a.shard.split("/")) if a.shard else None
    a.out = a.out[0]
    items = [(g, int(n)) for n in parse_fracs(a.ns) for g in parse_fracs(a.gammas)]      # small n first
    run_items(items, table_item if a.mode == "table" else map_item, a)
