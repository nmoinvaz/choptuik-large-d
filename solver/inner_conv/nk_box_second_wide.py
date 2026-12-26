#!/usr/bin/env python3
"""nk_box_second_wide.py: nk_box_second.py with the sharper constants on the complex disc (Lemma 10 of
proof/A_all_box_second.md, section 16), with the near columns computed in groups, so that a larger block fits in
memory, and with the degrees in e of the centre and of the approximate inverse over one interval as options (#361).  Every other line of the certificate is nk_box_second.py's, which this file imports and does not change.

    nk_box_second_wide.py interval K --centre=FILE --out=DIR [--group=10] [--kdeg=7] [--pa=3] [the options of nk_box_second.py interval]
        [--mutate=e0centre|drope|ainv|disc] [--probe=N [--probe_mutate=noinverse]]
    nk_box_second_wide.py cover --parts=CENTRE:DIR:CUT,... --out=DIR [--mutate=gap|join|radius|code]
    nk_box_second_wide.py centre ...                                  as nk_box_second.py centre
Every command exits 0 only when its check holds.  `cover` also takes the records of the programs that ACCEPTED names.
--mutate=disc runs the interval on a disc that reaches Re e < 0, where Lemma 10 does not hold: the program must refuse.
--mutate=code takes no record of an earlier program, so a cover that holds one must fail."""
import argparse
import hashlib
import json
import math
import os
import sys
from fractions import Fraction

import numpy as np

import nk_box_second as nk

say = nk.say
# the program of sections 12, 14 and 15 and its later form, which differs only at zero width (review of section 15)
ACCEPTED = {"7c2be77483b3166cd34a10144d1ce724905ddd9a1966091ef3f9b2e6f753315d",
            "a3dba206414672ad"}


# the hashes as the files were when this run read them
CODE = hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()
BASE = nk.code_hash()


def code_hash():
    return CODE


class Wide(nk.Interval):
    # ---- Lemma 10: the constants on the disc ----
    def consts(s, level, rho, q=0.0, er=None):
        if er is None: return super().consts(level, rho, q, er)
        R, mid = Fraction(s.cfg.rdisc), s.m
        if s.h:
            if not R > s.h: raise SystemExit("the disc must hold more than the interval")
            if not (R <= mid and mid + R < 1):
                raise SystemExit("Lemma 10 needs a disc in |e - m| <= R with R <= m and m + R < 1")
        e1 = er / (1 - er)
        return dict(eps=er, eps1=e1, beta=nk.UP / (rho * (1 - q)), gamma=nk.UP / (2 * rho * (1 - q)), d=nk.UP,
                    kappa=nk.UP, alpha=(1 / math.hypot(1, s.wlo) + er) * nk.UP / (1 - q))

    def second(s, rstar=nk.RSTAR, sr=1.0):
        # Lemma 9's Cauchy radii go to 2: each must stay below omega - r*
        if not 2.0 < s.wlo - rstar: raise SystemExit("the Cauchy radius is not below omega")
        super().second(rstar, sr)

    # ---- the near columns in groups of harmonics ----
    def nodes(s):
        J = s.cfg.J
        t, Wm = nk.cheb(nk.PD + 1); s.t, s.Wm = t, Wm
        s.node_F = []
        for ti in t:
            F, e, w = s.node_fields(ti)
            fac = nk.factors(J, s.mZ, e, w, float(nk.RHO))
            phi, _ = nk.center_phi(F, J, s.mZ, fac["al"])
            F.a["Phi"] = (phi, int(s.mZ[-1]))
            s.node_F.append((F, fac, e, w))
        first = [i for i, v in enumerate(s.nus) if v <= s.blk.M]
        rest = [i for i, v in enumerate(s.nus) if v > s.blk.M]
        g = s.cfg.group
        s.groups = [first] + [rest[k:k + g] for k in range(0, len(rest), g)] if g else [first + rest]
        s.Pk0, s.absPhi0 = s.interpolate_group(s.groups[0], True)

    def interpolate(s):
        pass                                                   # done group by group

    def columns_at(s, i, idx, omega):
        """P D Phi of the columns (omega, then q = 0.., nu in s.nus[idx]) at node i"""
        J, blk = s.cfg.J, s.blk
        F, fac, _, _ = s.node_F[i]
        nn, off = len(idx), 1 if omega else 0
        Phi = np.zeros((blk.n - 1, off + nn * (J + 2)), complex)
        sel = np.searchsorted(s.mZ, blk.mu)
        step = s.cfg.group or nn
        for a in range(0, nn, step):
            sub = idx[a:a + step]; om = omega and a == 0; o1 = 1 if om else 0

            def keep(p, o, a=a, sub=sub, om=om, o1=o1):
                if p > J: return
                rows = slice(p * blk.nm, (p + 1) * blk.nm)
                if om: Phi[rows, 0] = o[0, sel]
                for q in range((o.shape[0] - o1) // len(sub)):
                    Phi[rows, off + q * nn + a:off + q * nn + a + len(sub)] = o[o1 + q * len(sub):o1 + (q + 1) * len(sub)][:, sel].T

            nk.deriv(F, fac, J, J + 1, s.nus[sub], s.mE, s.mZ, om, False, keep)
            F.cache = {}
        return Phi

    def interpolate_group(s, idx, omega):
        """the t coefficients of the columns of one group, and |W| |Phi| summed over the nodes"""
        nodes = []
        for i in range(nk.PD + 1):
            nodes.append(s.columns_at(i, idx, omega))
            assert np.isfinite(nodes[-1]).all()
            say(f"  group of {len(idx)} harmonics, node {i + 1}/{nk.PD + 1} e = {s.node_F[i][2]:.6e}")
        absPhi = np.zeros(nodes[0].shape)
        for i in range(nk.PD + 1): absPhi += np.abs(s.Wm[:, i]).sum() * np.abs(nodes[i])
        for a in range(0, nodes[0].shape[1], 256):             # in place: no second copy of the nodes
            old = [x[:, a:a + 256].copy() for x in nodes]
            for k in range(nk.PD + 1): nodes[k][:, a:a + 256] = sum(s.Wm[k, i] * old[i] for i in range(nk.PD + 1))
        return nodes, absPhi

    def inverse(s):
        blk = s.blk
        ta, Wa = nk.cheb(nk.PA + 1)
        nus0 = s.nus[s.groups[0]]
        A = [np.zeros((blk.n, blk.n), complex) for _ in range(nk.PA + 1)]
        for j, tj in enumerate(ta):
            u = tj + 2 if s.mut == "ainv" else tj
            Phi = sum(s.Pk0[k] * u ** k for k in range(nk.PD + 1))
            inv = np.linalg.inv(blk.square(Phi, nus0)); del Phi
            for i in range(nk.PA + 1): A[i] += Wa[i, j] * inv
            del inv
        sg = blk.sigma
        for i in range(nk.PA + 1): A[i] = (A[i] + np.conj(A[i][sg][:, sg])) / 2
        s.A = A
        s.v = sum(np.abs(Ai).sum(axis=0) for Ai in s.A) * nk.UP
        s.adag = max(1.0, float(s.v.max()))
        say(f"approximate inverse: a = {s.adag:.3e}")

    def near(s):
        """nk_box_second.py's near(), one group of harmonics at a time: the same bounds of every column"""
        J, blk, cfg = s.cfg.J, s.blk, s.cfg
        nus = s.nus; nn = len(nus); nc = 1 + nn * (J + 2); n = blk.n
        inblk = np.zeros(nc, bool); row_of = np.zeros(nc, int)
        inblk[0] = True; row_of[0] = blk.ny
        for q in range(J + 1):
            for i, v in enumerate(nus):
                if v <= blk.M:
                    k = 1 + q * nn + i
                    inblk[k] = True; row_of[k] = q * blk.nm + int(np.where(blk.mu == v)[0][0])
        col1 = [1 + i for i, v in enumerate(nus) if v == 1]
        say("sup fields")
        sup = {k: nk.sup_field(s.cen[k]) for k in ("Y", "c", "E", "Z")}
        Psup = nk.sup_P(s)
        Pm = nk.pad_h(Psup, 2 * nk.MC)
        Pm[:sup["E"].shape[0]] += 2 * nk.pad_h(sup["E"], 2 * nk.MC)
        F = nk.Fields(c=(sup["c"], nk.MC + 1), E=(sup["E"], nk.MC + 1), Pm=(Pm, 2 * nk.MC), Y=(sup["Y"], nk.MC),
                      Z=(sup["Z"], nk.MC))
        Jw = cfg.Jw
        fac = nk.factors(Jw, s.mZ, None, None, float(nk.RHO), absolute=True, b=float(s.b), wmin=s.wlo)
        phi, lostphi = nk.center_phi(F, Jw, s.mZ, fac["al"])
        F.a["Phi"] = (phi, int(s.mZ[-1]))
        sel = np.searchsorted(s.mZ, blk.mu)
        outside = np.ones(len(s.mZ), bool); outside[sel] = False
        vr = s.v[:blk.ny].reshape(J + 1, blk.nm)
        cons = s.consts(None, float(nk.RHO))
        g = nk.gam(4 * (Jw + 3) * (2 * len(s.mZ) + Jw + 20))
        q_of = np.concatenate([[0], np.repeat(np.arange(J + 2), nn)])
        tail, wblk, lam, total, rounding = (np.zeros(nc) for _ in range(5))
        for gi, idx in enumerate(s.groups):
            omega = gi == 0; off = 1 if omega else 0; ng = len(idx); ncg = off + ng * (J + 2)
            glob = np.array([0] * off + [1 + q * nn + i for q in range(J + 2) for i in idx])
            say(f"group {gi + 1}/{len(s.groups)}: absolute recursion")
            step = cfg.group or ng
            for a in range(0, ng, step):
                sub = idx[a:a + step]; om = omega and a == 0; o1 = 1 if om else 0
                loc = np.array([0] * o1 + [1 + q * nn + i for q in range(J + 2) for i in sub])
                t_ = np.zeros(len(loc)); w_ = np.zeros(len(loc))

                def keep(p, o, t_=t_, w_=w_):
                    k = o.shape[0]
                    if p <= J:
                        t_[:k] += o[:, outside].sum(axis=1)
                        w_[:k] += o[:, sel] @ vr[p]
                    else:
                        t_[:k] += o.sum(axis=1)

                lost = nk.deriv(F, fac, Jw, J + 1, nus[sub], s.mE, s.mZ, om, True, keep)
                F.cache = {}; F.lcache = {}
                if om: lost["O"][0] += fac["normA"] / s.wlo * lostphi
                tail[loc] = t_; wblk[loc] = w_
                lam[loc] = nk.lost_solve(lost, s.F1a, float(nk.RHO), cons)
            # the matrix products
            Pk, absPhi = (s.Pk0, s.absPhi0) if gi == 0 else s.interpolate_group(idx, omega)
            say(f"group {gi + 1}/{len(s.groups)}: block products")
            here = inblk[glob]; rows = row_of[glob][here]; cols = np.where(here)[0]
            c1 = [k for k in range(ncg) if glob[k] in col1]

            def D(k):
                d = np.zeros((n, ncg), complex); d[:n - 1] = -Pk[k]
                if k == 0:
                    d[rows, cols] += 1
                    if omega: d[blk.ny, 0] -= 1
                    for c in c1: d[blk.ny, c] += 1
                return d

            tot = np.zeros(ncg); absD = np.zeros((n, ncg))
            for k in range(nk.PD + nk.PA + 1):
                Ek = np.zeros((n, ncg), complex)
                if k == 0: Ek[rows, cols] = 1
                for i in range(nk.PA + 1):
                    if 0 <= k - i <= nk.PD:
                        Dj = D(k - i)
                        if i == 0: absD += np.abs(Dj)              # each D once
                        Ek -= s.A[i] @ Dj
                        del Dj
                tot += np.abs(Ek).sum(axis=0)
            total[glob] = tot
            say(f"group {gi + 1}: block part at most {tot.max():.4f}")
            rounding[glob] = nk.gam(2 * n + 20) * (s.v @ absD) + nk.gam(2 * nk.PD + 20) * (s.v[:n - 1] @ absPhi) + 1e-14
            if gi == 0: del s.Pk0, s.absPhi0
            del Pk, absPhi
        rr = float(nk.RHO / nk.RHOP)
        far_rows = rr ** (Jw + 1 - q_of) * s.Cp
        far_rows[0] = rr ** (Jw + 1) * s.Cpw
        dlow = np.full(nc, s.dlow); dlow[0] = s.dlow_w
        dall = np.full(nc, s.dall); dall[0] = s.dall_w
        tail = tail * (1 + g) + far_rows + lam + dall
        delta = g * wblk * (1 + g) + s.adag * (lam + dlow)
        say("largest tail %.4f, largest lost %.2e, largest A x (rounding) %.2e, A x (field error + lost) %.2e"
            % (tail.max(), lam.max(), (g * wblk).max(), (s.adag * (lam + dlow)).max()))
        lam_leb = nk.lebesgue(s.t)
        interp = s.adag * (1 + lam_leb) * s.disc["tau"]
        s.near_parts = dict(block=total, rounding=rounding, interp=interp, node=lam_leb * delta, tail=tail)
        s.zcol = (total + rounding + interp + lam_leb * delta + tail) * nk.UP
        s.leb = lam_leb
        k = int(s.zcol.argmax())
        col = lambda k: "omega" if k == 0 else (int((k - 1) // nn), int(nus[(k - 1) % nn]))
        s.near_arg = col(k)
        s.near_top = [dict(at=col(int(i)), Z=float(s.zcol[i]),
                           **{n_: float(np.broadcast_to(v, nc)[i]) for n_, v in s.near_parts.items()})
                      for i in np.argsort(s.zcol)[::-1][:6]]
        for name, v in s.near_parts.items():
            say(f"  {name:8s} largest {np.max(v):.4g}")
        say("near columns: Z = %.4f at %s" % (s.zcol.max(), s.near_arg))
        inblock = np.zeros(nc, bool); inblock[1:] = (q_of[1:] <= J) & (np.tile(nus, J + 2) <= cfg.M)
        beside = ~inblock; beside[0] = False
        say("  omega column %.4g, block columns %.4g, beside the block %.4g"
            % (s.zcol[0], s.zcol[inblock].max(), s.zcol[beside].max()))
        s.F_abs = F


# ---- the cover, which also takes the records of the accepted earlier programs ----

def cover(cfg):
    """nk_box_second.py's cover, with each record's own cut of its centre: the earlier records hold degree 7"""
    known = {code_hash()}
    if cfg.mutate != "code": known |= ACCEPTED
    inner, shift = json.load, nk.shift_to
    degree = {}                                                # (a, b) -> the degree the record cut its centre at
    for part in cfg.parts.split(","):
        _, folder, cut = part.split(":")
        for k in range(int(cut)):
            path = nk.record_path(argparse.Namespace(out=folder, cut=int(cut), mutate=None), k)
            if not os.path.exists(path): continue
            with open(path) as f: r = inner(f)
            degree[Fraction(r["a"]), Fraction(r["b"])] = r["KDEG"]
    nk.KDEG = max(degree.values())

    def load(f):
        r = inner(f)
        if any(r.get("code_sha256", "").startswith(k) for k in known): r["code_sha256"] = "accepted"
        else: r["closes"] = False                              # a program this cover does not know
        return r

    def shift_own(cen, a, b, top):
        own = degree[a, b]
        c = shift(cen, a, b, own)
        out = {k: tuple(nk.pad_to(x, (top + 1,) + x.shape[1:]) for x in c[k]) for k in ("Y", "c", "E", "Z")}
        out["w"] = c["w"] + [0] * (top - own)
        return out

    nk.json = argparse.Namespace(load=load, dump=json.dump, loads=json.loads, dumps=json.dumps)
    nk.shift_to = shift_own
    if cfg.mutate == "code":                                   # its cover.json goes beside the real one, not over it
        cfg.mutate, cfg.out = None, cfg.out + "_code"
    return nk.cover(cfg)


def main():
    argv = sys.argv[1:]
    if argv and argv[0] == "centre": return nk.main()
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cmd", choices=["interval", "cover"])
    ap.add_argument("k", nargs="?", type=int, default=0)
    ap.add_argument("--centre")
    ap.add_argument("--out", required=True)
    ap.add_argument("--rdisc", default=str(nk.RDISC))
    ap.add_argument("--ratio", default="11/10")
    ap.add_argument("--pd", type=int, default=nk.PD)
    ap.add_argument("--parts")
    ap.add_argument("--cut", type=int, default=4)
    ap.add_argument("--J", type=int, default=60)
    ap.add_argument("--M", type=int, default=51)
    ap.add_argument("--nu1", type=int, default=91)
    ap.add_argument("--L", type=int, default=151)
    ap.add_argument("--Jw", type=int, default=160)
    ap.add_argument("--group", type=int, default=10, help="harmonics computed together; 0: all at once")
    ap.add_argument("--mutate", choices=["e0centre", "drope", "ainv", "disc", "gap", "join", "radius", "code"])
    ap.add_argument("--probe", type=int, default=0)
    ap.add_argument("--probe_mutate", choices=["noinverse"])
    ap.add_argument("--redo", action="store_true")
    ap.add_argument("--kdeg", type=int, default=nk.KDEG, help="degree of the centre over one interval")
    ap.add_argument("--pa", type=int, default=nk.PA, help="degree of the approximate inverse in e")
    cfg = ap.parse_args(argv)
    nk.RATIO, nk.PD, nk.KDEG, nk.PA = Fraction(cfg.ratio), cfg.pd, cfg.kdeg, cfg.pa
    if not nk.RATIO > 1: raise SystemExit("the second radius must be above rho")
    nk.ctx.prec = 200
    nk.code_hash = code_hash
    if cfg.cmd == "cover": return cover(cfg)
    nk.Interval = Wide
    inner = nk.versions
    nk.versions = lambda: dict(inner(), base_sha256=BASE, group=cfg.group)
    if cfg.mutate == "disc":
        cen, _ = nk.load_centre(cfg.centre)
        width = (cen["bmax"] - cen["amin"]) / cfg.cut
        cfg.rdisc = str((cen["amin"] + (cfg.k + Fraction(1, 2)) * width) * Fraction(1001, 1000))
    return nk.run_interval(cfg)


if __name__ == "__main__":
    raise SystemExit(main())
