"""An enclosure of L, the norm of the derivative of the flow map of one shooting group on the ball around the stored orbit of
solution 2 at D = 4 (notes/SECOND_EXISTENCE_L.md). All roundings upward by the factor UP of cone_tail.py (its margin, section 8
of the proof steps): a certificate up to the float64 margin and the assumed facts of the note.

    l_cert.py inputs  --exist2 DIR --exb DIR [--parts 0,250,506,559|all]
    l_cert.py ichi    ORBIT.npz --out ICHI.npy
    l_cert.py run     --exist2 DIR --ichi ICHI.npy [--groups 280] [--group 274 | --all] [--per 10] [--procs N] --out OUT.jsonl
    l_cert.py table   OUT.jsonl [--groups 280] [--S 5.199e5]
    l_cert.py selftest --exist2 DIR

`inputs` compares the certified profiles with the float orbit's profiles and the 14 links of the chain, with data 1 and the
partition of the run, with the values recorded by exb_split.py, which shares no code with this file. `run` starts each group
with data of size rho on the sets xi E_eta* (eta* = 0.215), carries the grid with the transport as cone_tail.run does, records in
every step the differences of the cone functions of the enclosure (rec), runs again with the coefficient profiles raised by
2 rec and requires the differences of the second run below 2 rec. Then L = (largest profile of the second run) / rho, on the
ellipse E_eta_m of the end of the group, whose growth from eta* the ellipse schedule of cone_tail.py allows (checked in balls).

Mutations (each must exit 1): prof99[:NAME] (the profile NAME, default PboX, times 0.99; `inputs`), smallell (the output ellipse
is E_eta*, not E_eta_m; `run`), volsign (one Volterra link with the sign of its coefficient turned), once (r2 compared with rec,
not 2 rec), swap (selftest: q and W exchanged). --ics X sets the factor on the float profile of 1/chi (1.1 by default): a sensitivity, not a control.
"""
import argparse
import csv
import json
import os
import sys
import time

import numpy as np
from flint import arb, ctx

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cone_defect import ETA, H, PROFILE, SC, up
from cone_tail import UP, Bbar, rate_below, schedule

MUT = None
ICS = 1.1
ETA_STAR = 0.215
INFL = 1e-6
SOL = {140: dict(m=4, rho=1e-7, S=2.6e5, eps=3.4e-24, dm=1.327e-3, cD=5.114e6, cconv=1.510e3),
       280: dict(m=2, rho=1e-7, S=5.199e5, eps=3.763e-25, dm=6.637e-4, cD=2.0754e7, cconv=3.0170e3)}
B_U2, X2 = 1.5356e4, 2.2918e4
LINKS = ["dPsi", "dch", "dchi", "db", "y", "dZ", "dF", "dM", "dchih", "dbh", "dbp", "dcp", "nq", "nw"]


class Fail(Exception):
    pass


def fail(msg):
    print("FAIL:", msg)
    sys.exit(1)


class Links(Bbar):
    """Bbar whose Volterra solve checks that its source and coefficient are nonnegative and the cells narrow enough."""

    calls = 0

    def volterra(self, k, f, g):
        self.calls += 1
        if MUT == "volsign" and self.calls == 2:
            g = -g
        if not ((f >= 0).all() and (g >= 0).all()):
            raise Fail("a Volterra link has a negative source or coefficient")
        if not (self.w[k] * g / self.pw[k] < 0.5).all():
            raise Fail("a cell is too wide for the Volterra bound")
        return super().volterra(k, f, g)

    def __call__(self, P):
        self.calls = 0
        return super().__call__(P)


def chain(B, c, q, W):
    """The 14 links of B-bar (the chain of cone_tail.terms with sg = 1) for data profiles (q, W), and the profiles of the
    differences of the cone functions of x-bar + y for data profiles (q, W) that cone_ball.differences builds."""
    B.calls = 0
    A, V = B.A, B.volterra
    I = lambda f: B.sbar * np.cumsum(B.w[0] * f, axis=0)
    sbx = B.sbar * B.x[:, None]
    r = {}
    r["dPsi"] = dPsi = A(1, q)
    r["dch"] = dch = V(1, c["c1"] * W + 2 * c["sPsi"] * dPsi, c["skap"])
    r["dchi"] = dchi = c["chi"] * I(W + 2 * dch)
    r["db"] = db = V(0, dchi + 2 * c["sbeta"] * dch, 2 * c["c"])
    r["y"] = y = c["Psi"] * db + c["beta"] * dPsi + c["sZ"] * dch
    r["dZ"] = dZ = V(0, y, c["c"])
    r["dF"] = dF = 2 * c["PboX"] * dPsi + c["P2oX"] * db + c["P2boX2"] * dchi
    r["dM"] = dM = V(2, dF + c["sM"] * dch, c["c"])
    r["dchih"] = dchih = A(0, c["kap"] * dchi + c["chi"] * (W + 2 * dch))
    two = 2 * c["ch"] * db + 2 * c["beta"] * dch
    r["dbh"] = dbh = A(1, dchih + two)
    r["dbp"] = dbp = dchih + dbh + two
    r["dcp"] = dcp = c["c1"] * (W + dch) + c["sWc"] * dch + 2 * c["sPsi"] * dPsi
    r["nq"] = (c["Psi"] * dbp + c["bp"] * dPsi + c["q2P"] * dbh + c["bh"] * (q + 2 * dPsi) + c["Z"] * dcp + c["cp"] * dZ
               + c["bPcZ"] * dch + c["ch"] * (y + c["c1"] * dZ))
    r["nw"] = 2 * c["Psi"] * dZ + 2 * c["Z"] * dPsi + 2 * c["M"] * dchi + 2 * c["chi"] * dM
    dc = sbx * dch
    r["diff"] = dict(Psi=dPsi, sPsi=sbx * dPsi, ch=dch, c=dc, c1=dc, kap=W + 2 * dch, skap=sbx * (W + 2 * dch), chi=dchi, beta=db,
                     sbeta=sbx * db, Z=dZ, sZ=sbx * dZ, M=dM, sM=sbx * dM, bh=dbh, bp=dbp, cp=dcp, q2P=q + 2 * dPsi, sWc=sbx * (W + dch),
                     bPcZ=c["beta"] * dPsi + c["Psi"] * db + c["c1"] * dZ + c["Z"] * dc, PboX=None, P2oX=None, P2boX2=None, q=q, W=W)
    return r


def raise_c(c, d, ic, f=2.0):
    """Coefficient profiles of x-bar + y for differences of profile f d: the profiles plus f d, and for the three functions with
    1/chi, the increments of the product of the profiles of its factors (sums of nonnegative terms, ic the profile of 1/chi, changing
    by at most 2 ic^2 f dchi while f dchi ic < 1/2)."""
    out = {k: c[k] + f * d[k] for k in PROFILE if d[k] is not None}
    a, b, e = f * d["Psi"], f * d["beta"], f * d["chi"]
    if not (ic * e < 0.5).all():
        raise Fail("the inflation of 1/chi: 2 rec dchi sup|1/chi| is not below 1/2")
    di = 2 * ic * ic * e
    P, bn, i2 = c["Psi"], c["beta"], ic + di
    out["PboX"] = c["PboX"] + a * (bn + b) * i2 + P * b * i2 + P * bn * di
    out["P2oX"] = c["P2oX"] + (2 * P * a + a * a) * i2 + P * P * di
    out["P2boX2"] = c["P2boX2"] + (2 * P * a + a * a) * (bn + b) * i2 * i2 + P * P * b * i2 * i2 + P * P * bn * (2 * ic * di + di * di)
    return {k: v * UP for k, v in out.items()}


def prof_files(exist2):
    keys = ["a1", "a2", "b", "c", "d", "e"] if os.path.exists(os.path.join(exist2, "prof_a1.npz")) else list("abcde")
    return [os.path.join(exist2, f"prof_{k}.npz") for k in keys]


def load_cert(exist2):
    ds = [np.load(f) for f in prof_files(exist2)]
    at = 0
    for d in ds:
        if int(d["first"]) != at or tuple(d["names"]) != PROFILE:
            fail("the files of profiles do not follow each other or their names differ")
        at = int(d["last"])
    prof = np.concatenate([d["prof"] for d in ds])
    if MUT and MUT.startswith("prof99"):
        prof[:, PROFILE.index(MUT.partition(":")[2] or "PboX")] *= 0.99
    return prof, np.array(ds[0]["xi"]), float(ds[0]["T"]) * (1 + 1e-15)


def digest(exist2):
    import hashlib
    return hashlib.sha256(b"".join(open(f, "rb").read() for f in prof_files(exist2))).hexdigest()[:16]


def digest_file(path):
    import hashlib
    return hashlib.sha256(open(path, "rb").read()).hexdigest()[:16]


def sbar_up():
    return float(up(arb(SC.numerator) / SC.denominator + arb(H.numerator) / H.denominator * (arb(ETA.numerator) / ETA.denominator).cosh())) * (1 + 1e-14)


def grid_for(h, eta, cells=40, top=1e-7):
    g1 = 1 / (float(SC) + float(H) * np.cosh(eta)) * (1 + 1e-14)
    eps = -np.expm1(-h) * g1 * (1 + 1e-14)
    fac = (1 + 1e-14) / (1 - eps)
    n = int(np.ceil(np.log(1 / top) / (cells * -np.log1p(-eps)))) + 2
    dl = top * np.exp(np.arange(n) * cells * -np.log1p(-eps))[::-1]
    return np.r_[dl[dl < 1 - 1e-4], 0.0], fac


def ellipse(dm, tau):
    """Checks that the output of the group is claimed on the ellipse E_(eta* + dm) of the closing test, and in balls that an
    ellipse growing linearly from eta* to eta* + dm in time tau grows no faster than the transport allows."""
    claimed = ETA_STAR + (0.0 if MUT == "smallell" else dm)
    if claimed < ETA_STAR + dm:
        raise Fail(f"the output is on the ellipse of eta {claimed:.6f}, the closing test needs {ETA_STAR + dm:.6f}")
    ctx.prec = 80
    need = arb(dm) / arb(tau) * (1 + arb(1e-12))
    if not need < rate_below(ETA_STAR, claimed):
        raise Fail(f"the ellipse grows too fast between eta {ETA_STAR:.6f} and {claimed:.6f}")
    return claimed


def flow(B, parts, per, h, dl0, fac, rho, icp, recs, diag=None):
    """Carried-grid steps of cone_tail.run from data rho on the sets xi E_eta*. recs None: records the differences of each step's
    enclosure. Otherwise the coefficients are raised by 2 rec and the differences of the enclosure must stay below 2 rec."""
    em = np.exp(-h) * (1 + 1e-14)
    nx = lambda Q: np.concatenate([Q[:, 1:], Q[:, -1:]], axis=1)
    dl = dl0.copy()
    P = np.full((2, len(dl), 1), rho)
    top, out, worst, n = rho, [], 0.0, 0
    for p in parts:
        for _ in range(per):
            B.grid(dl)
            B.at(p)
            if recs is not None:
                ic = icp[p][B.i][:, None]
                B.c = raise_c(B.c, recs[n], ic)
            b0 = B(nx(P))
            Q = (P + h * b0) * (1 + 1e-3)
            for _ in range(60):
                bQ = B(nx(Q))
                need = (P + h * bQ) * UP
                if (Q >= need).all():
                    break
                Q = np.maximum(Q, need * (1 + 1e-3))
            else:
                raise Fail("no enclosure of a step after 60 trials")
            Pn = np.maximum.accumulate((em * P + h * b0 + 0.5 * h * h * B(nx(bQ))) * UP, axis=1)
            d = chain(B, B.c, nx(Q)[0], nx(Q)[1])["diff"]
            d = {k: None if v is None else v * UP for k, v in d.items()}
            if recs is None:
                out.append(d)
            else:
                fac2 = 1.0 if MUT == "once" else 2.0
                for k, v in d.items():
                    if v is not None:
                        r = float((v / (fac2 * recs[n][k])).max())
                        worst = max(worst, r)
                        if diag is not None and r > diag.get(k, (0, 0))[0]:
                            diag[k] = (r, n)
            n += 1
            P = Pn
            top = max(top, float(P.max()))
            dl = dl * fac
            keep = dl < 1 - 1e-6
            dl, P = dl[keep], P[:, keep]
    return top, out, worst


_W = {}


def _init(exist2, ichi, mut, per, ics):
    global MUT, ICS
    MUT, ICS = mut, ics
    prof, xi, T = load_cert(exist2)
    prof = prof * (1 + INFL)
    _W.update(prof=prof, xi=xi, T=T, icp=np.load(ichi) * ICS * (1 + INFL), per=per)
    _W["B"] = Links(prof, xi, sbar_up())


def _group(args):
    g, groups, rho = args
    s = dict(SOL[groups], rho=rho)
    prof, T, per, B, icp = _W["prof"], _W["T"], _W["per"], _W["B"], _W["icp"]
    n, m = prof.shape[0], s["m"]
    tau = T / groups
    t0 = time.time()
    row = dict(group=g, groups=groups, per=per, rho=rho)
    try:
        em = ellipse(s["dm"], tau)
        h = T / n / per * (1 + 1e-14)
        dl, fac = grid_for(h, ETA_STAR)
        parts = range(g * m, (g + 1) * m)
        _, recs, _ = flow(B, parts, per, h, dl, fac, s["rho"], icp, None)
        top, _, worst = flow(B, parts, per, h, dl, fac, s["rho"], icp, recs)
        row.update(L=top / s["rho"], ratio=worst, ok=bool(worst < 1), eta_m=em)
    except Fail as e:
        row.update(L=None, ratio=None, ok=False, why=str(e))
    row["secs"] = round(time.time() - t0, 2)
    return row


def closing(c, L):
    K2 = 2 * L / c["rho"] + 2 * (c["cD"] + B_U2 * c["cconv"]) * L + X2
    return 4 * c["S"] ** 2 * K2 * c["eps"]


def cmd_run(a):
    import multiprocessing as mp
    groups = a.groups
    todo = list(range(groups)) if a.all else [int(v) for v in a.group.split(",")]
    done = set()
    if os.path.exists(a.out):
        done = {json.loads(l)["group"] for l in open(a.out) if l.strip()}
    todo = [g for g in todo if g not in done]
    print(f"profile files sha256 {digest(a.exist2)}, ichi file sha256 {digest_file(a.ichi)}, rho {a.rho or SOL[groups]['rho']:g}, per {a.per}")
    init = (a.exist2, a.ichi, MUT, a.per, ICS)
    rows = []
    with open(a.out, "a") as f:
        if a.procs > 1 and len(todo) > 1:
            pool = mp.get_context("spawn").Pool(a.procs, _init, init)
            it = pool.imap_unordered(_group, [(g, groups, a.rho or SOL[groups]["rho"]) for g in todo], chunksize=1)
        else:
            _init(*init)
            it = (_group((g, groups, a.rho or SOL[groups]["rho"])) for g in todo)
        for r in it:
            f.write(json.dumps(r) + "\n")
            f.flush()
            rows.append(r)
            print(f"group {r['group']:3d}: L {r['L'] if r['L'] is None else format(r['L'], '.4e')}, r2 / 2 rec {r['ratio']}, ok {r['ok']}, {r['secs']} s"
                  + (f", {r['why']}" if "why" in r else ""), flush=True)
    bad = [r for r in rows if not r["ok"]]
    if bad:
        fail(f"{len(bad)} groups do not close: " + ", ".join(str(r["group"]) for r in bad[:10]))
    print("PASS run")


def cmd_table(a):
    rows = {}
    for l in open(a.file):
        if l.strip():
            r = json.loads(l)
            rows[r["group"]] = r
    s = dict(SOL[a.groups])
    if a.S:
        s["S"] = a.S
    if len(rows) != a.groups or not all(r["ok"] for r in rows.values()):
        fail(f"{len(rows)} of {a.groups} groups, {sum(not r['ok'] for r in rows.values())} not closing")
    L = np.array([rows[g]["L"] for g in range(a.groups)])
    rhos = {r["rho"] for r in rows.values()}
    if len(rhos) != 1:
        fail("the groups were run at different rho")
    s["rho"] = rhos.pop()
    if not 2 * s["S"] * s["eps"] <= s["rho"]:
        fail(f"rho {s['rho']:g} is below the radius 2 S eps = {2 * s['S'] * s['eps']:.3g} of the ball")
    print(f"rho {s['rho']:g}, radius of the ball 2 S eps {2 * s['S'] * s['eps']:.3g}")
    print("group,L,ratio")
    for g in range(a.groups):
        print(f"{g},{L[g]:.6e},{rows[g]['ratio']:.4f}")
    gm = int(L.argmax())
    print(f"largest L {L.max():.6e} (group {gm}), smallest {L.min():.4e} (group {int(L.argmin())}), largest r2/(2 rec) "
          f"{max(r['ratio'] for r in rows.values()):.4f}, eta_m {rows[gm]['eta_m']:.6f}")
    prod = closing(s, L.max())
    print(f"4 S^2 K2 eps with S = {s['S']:.4g}: {prod:.4f}")
    Lm = L.max()
    cT = s["cD"] + B_U2 * s["cconv"]
    print(f"K2 = {2 * Lm / s['rho'] + 2 * cT * Lm + X2:.4e}: 2L/rho {2 * Lm / s['rho']:.4e}, 2 c_T L {2 * cT * Lm:.4e}, X2 {X2:.4e}, c_T {cT:.4e}")
    a1 = 2 / s["rho"] + 2 * (s["cD"] + B_U2 * s["cconv"])
    print(f"the product is 1 at S = {s['S'] / prod ** 0.5:.4g} (L fixed) and at L = {(1 / (4 * s['S'] ** 2 * s['eps']) - X2) / a1:.4g} (S fixed)")


def cmd_selftest(a):
    """The differences of chain() against cone_ball.differences (two implementations of the same links, the second written for the
    float run) on random nonnegative data, and the raised profiles against cone_ball.raise_by where 1/chi does not enter."""
    import cone_ball as cb
    prof, xi, T = load_cert(a.exist2)
    prof = prof * (1 + INFL)
    rng = np.random.default_rng(7)
    B = Links(prof, xi, sbar_up())
    C = cb.Cells(prof, xi, sbar_up())
    dl, _ = grid_for(T / 5600, ETA_STAR)
    B.grid(dl)
    C.grid(dl)
    worst = 0.0
    for p in (0, 274, 559):
        B.at(p)
        C.at(p)
        q, W = rng.random((len(dl), 1)), rng.random((len(dl), 1))
        d = chain(B, B.c, *((W, q) if MUT == "swap" else (q, W)))["diff"]
        e = cb.differences(C, C.c, q, W)
        for k, v in e.items():
            if v is not None:
                worst = max(worst, float(np.max(np.abs(d[k] / v - 1))))
        r1, r2 = raise_c(B.c, d, np.zeros_like(q)), cb.raise_by(C.c, e, 2.0)
        for k in PROFILE:
            if k not in ("PboX", "P2oX", "P2boX2"):
                worst = max(worst, float(np.max(np.abs(r1[k] / (r2[k] * UP) - 1))))
    print(f"chain and raise_c against cone_ball: largest relative difference {worst:.3e}")
    if not worst < 1e-12:
        fail("chain or raise_c differs from cone_ball")
    print("PASS selftest")


def cmd_ichi(a):
    import cone_majorant as cm
    M = cm.Majorant(a.orbit, float(ETA), 140, shells=40)
    xi = np.arange(1, 41) * 0.025
    ic = np.array([np.interp(xi, M.shells, row[cm.NAMES.index("ichi")]) for row in M.prof])
    np.save(a.out, ic)
    print(f"profile of 1/chi, {ic.shape}, from {ic.min():.6f} to {ic.max():.6f}")


def cmd_ichicert(a):
    """Joins the files of `cone_defect.py verify --ichi` into the certified profile of 1/chi (560 parts, 40 sets) and checks it: the
    files follow each other, it lies above the float orbit's profile (the file of --ichi) and below --ics times it, it does not fall with
    the set, and its product with the certified profile of chi is at least 1 (|chi| |1/chi| = 1)."""
    files = [np.load(f) for f in a.file.split(",")]
    at, rows, bad = 0, [], []
    for d in files:
        if int(d["first"]) != at or tuple(d["names"]) != ("ichi",):
            fail("the files of 1/chi do not follow each other")
        at = int(d["last"])
        rows.append(d["prof"][:, 0, :])
    ic = np.concatenate(rows)
    if at != int(files[0]["Nw"]) or ic.shape != (560, 40):
        fail(f"the files cover windows up to {at} and the profile has shape {ic.shape}")
    if MUT == "ichi99":
        ic = ic * 0.99
    fl = np.load(a.ichi)
    prof, xi, T = load_cert(a.exist2)
    chi = prof[:, PROFILE.index("chi"), :]
    r = ic / fl
    print(f"certified 1/chi profile over the float orbit's: from {r.min():.6f} to {r.max():.6f}, median {np.median(r):.6f}")
    print(f"certified 1/chi profile from {ic.min():.6f} to {ic.max():.6f}; float from {fl.min():.6f} to {fl.max():.6f}")
    print(f"least product with the certified chi profile {float((ic * chi).min()):.6f}, smallest rise with the set {float(np.diff(ic, axis=1).min()):.3e}")
    crude = np.exp(xi[None, :] * sbar_up() * prof[:, PROFILE.index("kap"), :])
    print(f"the bound exp(xi sbar sup|kappa|) of the ray integral, from {crude.min():.4f} to {crude.max():.1f}; over the certified profile: "
          f"median {np.median(crude / ic):.2f}, largest {(crude / ic).max():.1f}, the parts above it {int((crude < ic).sum())}")
    if not r.min() >= 1.0:
        bad.append(f"the certified profile lies below the float orbit's (ratio {r.min():.6f})")
    if not r.max() <= a.ics:
        bad.append(f"the certified profile is above {a.ics} times the float one (ratio {r.max():.6f})")
    if not (ic * chi).min() >= 1.0:
        bad.append("the product with the profile of chi is below 1")
    if not np.diff(ic, axis=1).min() >= -1e-12:
        bad.append("the profile falls with the set")
    if bad:
        fail("; ".join(bad))
    np.save(a.out, ic)
    print(f"wrote {a.out}, sha256 {digest_file(a.out)}")
    print("PASS ichicert")


def cmd_profdiff(a):
    """The profiles of --exist2 (the run of the orbit file as it is) against those of --exb's directory of staged orbit files: the
    relative difference must be far below the inflation INFL that the runs multiply them by."""
    prof, _, _ = load_cert(a.exist2)
    old, _, _ = load_cert(a.exb)
    if MUT == "pd":
        prof = prof * 1.01
    r = prof / old
    print(f"profiles over the staged orbits' profiles: from {r.min():.15f} to {r.max():.15f}; inflation {INFL:g}")
    if not (np.abs(r - 1) < INFL / 10).all():
        fail("the profiles differ by more than a tenth of the inflation")
    print("PASS profdiff")


def cmd_diag(a):
    """For the groups of --group at --rho: the largest r2 / (2 rec) of each key with its step, the largest ic 2 rec(chi), and whether
    a Volterra coefficient or the inflation of 1/chi stops the second run."""
    _init(a.exist2, a.ichi, MUT, a.per, a.ics)
    prof, T, B, icp = _W["prof"], _W["T"], _W["B"], _W["icp"]
    n, s = prof.shape[0], dict(SOL[a.groups], rho=a.rho or SOL[a.groups]["rho"])
    h = T / n / a.per * (1 + 1e-14)
    dl, fac = grid_for(h, ETA_STAR)
    for g in [int(v) for v in a.group.split(",")]:
        parts = range(g * s["m"], (g + 1) * s["m"])
        _, recs, _ = flow(B, parts, a.per, h, dl, fac, s["rho"], icp, None)
        diag = {}
        try:
            top, _, worst = flow(B, parts, a.per, h, dl, fac, s["rho"], icp, recs, diag)
            why = ""
        except (Fail, OverflowError, AssertionError) as e:
            top, worst, why = 0.0, 0.0, f"stopped: {e}"
        rc = max(float(r["chi"].max()) for r in recs)
        ranked = sorted(diag.items(), key=lambda kv: -kv[1][0])[:6]
        print(f"group {g} rho {s['rho']:g}: largest r2/(2 rec) {worst:.4f}, L {top / s['rho']:.4e}, largest rec(chi) {rc:.3e} {why}")
        print("  keys by r2/(2 rec) (step): " + ", ".join(f"{k} {v[0]:.3f} ({v[1]})" for k, v in ranked))


def cmd_inputs(a):
    """The certified profiles against the float orbit's, and the links of the plain chain with data 1 on the partition of the run
    against the values recorded by exb_split.py: each recorded value is the exact one times 1 + 1e-9, up to the rounding."""
    prof, xi, T = load_cert(a.exist2)
    prof = prof * (1 + INFL)
    n = prof.shape[0]
    print(f"profile files sha256 {digest(a.exist2)}")
    fl = np.load(os.path.join(a.exb, "bbar_split_prof.npz"))["fl"]
    ratio = prof / (1 + INFL) / np.maximum(fl, 1e-300)
    worst = float(np.min(ratio))
    print(f"certified profile over the float orbit's, smallest ratio over parts, names and sets: {worst:.6f}, largest {np.max(ratio):.4f}")
    print("largest ratio by name: " + ", ".join(f"{n} {ratio[:, i].max():.3f}" for i, n in enumerate(PROFILE)))
    bad = []
    if not worst >= 1.0:
        bad.append("a certified profile lies below the float orbit's")
    eta0 = schedule(T)
    h = T / (n * 10) * (1 + 1e-14)
    dl, _ = grid_for(h, eta0)
    B = Links(prof, xi, sbar_up())
    B.grid(dl)
    rows = list(csv.DictReader(open(os.path.join(a.exb, "bbar_split.csv"))))
    parts = range(n) if a.parts == ["all"] else a.parts
    gaps = []
    one = np.ones((len(dl), 1))
    for p in parts:
        B.at(p)
        try:
            r = chain(B, B.c, one, one)
            nq, nw = B(np.ones((2, len(dl), 1)))[:, -1, 0] / UP
        except Fail as e:
            bad.append(f"part {p}: {e}")
            continue
        got = {k: float(r[k][-1, 0]) for k in LINKS}
        if abs(got["nq"] / nq - 1) > 1e-12 or abs(got["nw"] / nw - 1) > 1e-12:
            bad.append(f"part {p}: the chain and cone_tail's B-bar differ")
        for k in LINKS:
            gap = float(rows[p]["cert_" + k]) / got[k] - 1
            gaps.append(gap)
            if not abs(gap - 1e-9) < 2e-10:
                bad.append(f"part {p} link {k}: recorded / computed - 1 = {gap:.3e}, expected 1e-9")
    g = np.array(gaps or [np.nan])
    print(f"{len(parts)} parts x {len(LINKS)} links: recorded / computed - 1 from {g.min():.4e} to {g.max():.4e}")
    if bad:
        fail("; ".join(bad[:6]) + (f" (and {len(bad) - 6} more)" if len(bad) > 6 else ""))
    print("PASS inputs")


def main():
    global MUT, ICS
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd")
    ap.add_argument("file", nargs="?")
    ap.add_argument("--exist2")
    ap.add_argument("--exb")
    ap.add_argument("--ichi")
    ap.add_argument("--out")
    ap.add_argument("--groups", type=int, default=280)
    ap.add_argument("--group", default="274")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--per", type=int, default=10)
    ap.add_argument("--procs", type=int, default=1)
    ap.add_argument("--S", type=float)
    ap.add_argument("--rho", type=float)
    ap.add_argument("--ics", type=float, default=1.1)
    ap.add_argument("--parts", type=lambda s: ["all"] if s == "all" else [int(v) for v in s.split(",")], default=[0, 250, 506, 559])
    ap.add_argument("--mutate")
    a = ap.parse_args()
    MUT = a.mutate
    ICS = a.ics
    a.orbit = a.file
    if a.cmd == "run":
        cmd_run(a)
    elif a.cmd == "table":
        cmd_table(a)
    elif a.cmd == "ichi":
        cmd_ichi(a)
    elif a.cmd == "ichicert":
        cmd_ichicert(a)
    elif a.cmd == "profdiff":
        cmd_profdiff(a)
    elif a.cmd == "diag":
        cmd_diag(a)
    elif a.cmd == "selftest":
        cmd_selftest(a)
    elif a.cmd == "inputs":
        cmd_inputs(a)
    else:
        fail("unknown command")


if __name__ == "__main__":
    main()
