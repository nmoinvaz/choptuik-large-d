"""T2's harmonic levels (b) (hp/trackb2/PLAN.md, amendment 5, #1148): a nested Newton solve of B2's rows by harmonic
level, after solver/inner_stokes/hier.py.

Coordinates: y = (P's odd harmonics a_1, b_1, ..., a_7, b_7 on the lanes, c0 on the lanes, Delta), X = E y; rows
G = W F, the selection rows turned into odd harmonics by the lanes' DFT (no de-mixing), the gauge and phase rows as they
are. Levels, outer to inner:
  L1  rows h1, gauge, phase; unknowns a_1, b_1, c0, Delta (Delta in the outermost level, as hier.py's (A, w))
  L3  rows h3; unknowns a_3, b_3
  L5  rows h5; unknowns a_5, b_5
  L7  rows h7; unknowns a_7, b_7
(--levels=1 puts every row and unknown in one level: plain Newton, the control.)

Each level is a Newton solve on its own rows with every inner level re-solved inside each evaluation. Its step is
Newton's on the Schur complement S = J_kk - J_kH J_HH^-1 J_Hk of the exact Jacobian (t2_core.evaluate, tangents), with
the residual corrected for the inner levels' (r_k - J_kH J_HH^-1 r_H). The inner unknowns are moved onto the linearized
inner zeros (-J_HH^-1 (r_H + J_Hk dy_k), hier.py's --predict). A trial with damping lam = 1, 1/2, ..., 1/32 is accepted
when it lowers |r_k| by the factor 1 - 1e-4 lam. A level stops at its floor: a full step that cuts |r_k| by less than
10x, or no accepted trial. The first floor of each inner level is recorded; later solves of that level stop at once
below 3x it (hier.py's --floor). The outer level also stops when max|G| <= 2^-(P - 40).

Pass (amendment 5, b1 pilot): T2's (i), |Delta - Delta*| <= 1e-30 and max|P - P*| <= 1e-30, with the outer residual at
least squaring (r_(k+1) <= max(100 r_k^2, 2^-(P - 30))) on every outer step that starts below 1e-8.

    python3 t2_levels.py --D=1000 [--bits=282] [--start=1e-20] [--levels=4|1] [--maxeval=60] [--out=DIR]

Writes DIR/t2b_D<D>_b<bits>_s<start>[_L1].json; exit status 0 when (i) holds (--levels=1: when it does not, the control
firing), 1 otherwise.
"""
import json
import sys
import time

import mpmath as mp

import t2_core as C
import t2_source as Ts


def opts(argv):
    return dict(a[2:].partition("=")[::2] for a in argv if a.startswith("--"))


class Stop(Exception):
    pass


class Levels:
    def __init__(self, pb, nlev=4, maxeval=60, verbose=1):
        self.pb, self.verbose, self.maxeval = pb, verbose, maxeval
        M, Nu = pb.M, pb.Nu
        self.M, self.Nu = M, Nu
        self.dig = int(pb.bits * 0.30103) + 12
        mp.mp.dps = self.dig
        H = list(range(1, M, 2))
        th = [mp.pi * i / M for i in range(M)]
        T = mp.matrix(M, M)
        for j, h in enumerate(H):
            for i in range(M):
                T[i, 2 * j], T[i, 2 * j + 1] = mp.cos(h * th[i]), mp.sin(h * th[i])
        Ti = mp.inverse(T)
        self.E, self.Ei, self.W = mp.eye(Nu), mp.eye(Nu), mp.eye(Nu)
        for i in range(M):
            for j in range(M):
                self.E[i, j], self.Ei[i, j], self.W[i, j] = T[i, j], Ti[i, j], Ti[i, j]
        g = list(range(M, 2 * M))
        if nlev == 1:
            self.levels = [(list(range(Nu)), list(range(Nu)))]
        else:
            self.levels = [([0, 1] + g + [2 * M], [0, 1] + g + [2 * M])] + [([2 * j, 2 * j + 1], [2 * j, 2 * j + 1])
                                                                            for j in range(1, len(H))]
        self.floor = {}
        self.nev, self.cpu, self.cache = 0, 0.0, {}
        self.tol = mp.mpf(2) ** (-(pb.bits - 40))

    def mpv(self, v):
        return mp.mpf(v.str(self.dig, radius=False))

    def X_of(self, y):
        x = self.E * y
        return [C.arb(mp.nstr(x[k], self.dig + 5, strip_zeros=False)).mid() for k in range(self.Nu)]

    def ev(self, y):
        key = tuple(mp.nstr(v, self.dig) for v in y)
        if key in self.cache:
            return self.cache[key]
        if self.nev >= self.maxeval:
            raise Stop("evaluation cap %d" % self.maxeval)
        F, J, st = self.pb.evaluate(self.X_of(y))
        self.nev += 1
        self.cpu += st["cost_cpu_s"]
        G = self.W * mp.matrix([self.mpv(v) for v in F])
        JG = self.W * mp.matrix([[self.mpv(v) for v in row] for row in J]) * self.E
        out = (G, JG, st)
        self.cache[key] = out
        if self.verbose >= 2:
            print("    eval %d: max|G| %.3e, %.0f s CPU (unconverged %s)" % (self.nev, float(max(abs(v) for v in G)),
                                                                          st["cost_cpu_s"], st.get("unconverged")))
            sys.stdout.flush()
        return out

    def sub(self, A, r, c):
        return mp.matrix([[A[i, j] for j in c] for i in r])

    def vec(self, v, r):
        return mp.matrix([v[i] for i in r])

    def solve(self, k, y, hist=None):
        """levels k.. solved (k = 0 outermost), from y; returns (y, G, JG)"""
        if k == len(self.levels):
            G, JG, _ = self.ev(y)
            return y, G, JG
        y, G, JG = self.solve(k + 1, y)
        rows, unk = self.levels[k]
        ir = [r for lv in self.levels[k + 1:] for r in lv[0]]
        iu = [u for lv in self.levels[k + 1:] for u in lv[1]]
        nr = mp.norm(self.vec(G, rows))
        if hist is not None:
            hist.append(self.record(y, G))
        for it in range(40):
            if k > 0 and k in self.floor and nr <= 3 * self.floor[k]:
                break
            if k == 0 and max(abs(v) for v in G) <= self.tol:
                break
            A, rk = self.sub(JG, rows, unk), self.vec(G, rows)
            if ir:
                Bm, Cm, Dm = self.sub(JG, rows, iu), self.sub(JG, ir, unk), self.sub(JG, ir, iu)
                rH = self.vec(G, ir)
                Di = mp.inverse(Dm)
                S = A - Bm * (Di * Cm)
                rc = rk - Bm * (Di * rH)
            else:
                S, rc = A, rk
            step = -mp.lu_solve(S, rc)
            acc = None
            for lam in (1, mp.mpf(1) / 2, mp.mpf(1) / 4, mp.mpf(1) / 8, mp.mpf(1) / 16, mp.mpf(1) / 32):
                yt = y.copy()
                for a, u in enumerate(unk):
                    yt[u] += lam * step[a]
                if ir:
                    pred = -(Di * (rH + Cm * (lam * step)))
                    for a, u in enumerate(iu):
                        yt[u] += pred[a]
                try:
                    yt, Gt, JGt = self.solve(k + 1, yt)
                except Stop:
                    raise
                except Exception as e:  # a path that fails at the trial point: rejected
                    if self.verbose:
                        print("  level %d trial lam %s failed: %s" % (k, mp.nstr(lam, 3), e))
                    continue
                ntr = mp.norm(self.vec(Gt, rows))
                if ntr < (1 - mp.mpf("1e-4") * lam) * nr:
                    acc = (lam, yt, Gt, JGt, ntr)
                    break
            if acc is None:
                if k > 0:
                    self.floor.setdefault(k, nr)
                why = "no accepted trial"
                break
            lam, y, G, JG, ntr = acc
            cut = ntr / nr
            if self.verbose and (k == 0 or self.verbose >= 2):
                print("  level %d it %d: |r| %.3e -> %.3e (lam %s), max|G| %.3e, %d evaluations, %.0f s CPU" % (
                    k, it, float(nr), float(ntr), mp.nstr(lam, 3), float(max(abs(v) for v in G)), self.nev, self.cpu))
                sys.stdout.flush()
            nr = ntr
            if hist is not None:
                hist.append(self.record(y, G))
            if lam == 1 and cut > mp.mpf("0.1"):
                if k > 0:
                    self.floor.setdefault(k, nr)
                break
        return y, G, JG

    def record(self, y, G):
        X = self.E * y
        pb, M = self.pb, self.M
        return dict(res=float(max(abs(v) for v in G)), dDelta=float(abs(X[2 * M] - self.mpv(pb.Dst))),
                    dP=float(max(abs(X[i] - self.mpv(pb.Pst[i])) for i in range(M))),
                    dc0=float(max(abs(X[M + i] - self.mpv(pb.c0st[i])) for i in range(M))), nev=self.nev,
                    cpu=round(self.cpu, 1))


def main():
    o = opts(sys.argv[1:])
    D, bits = int(o["D"]), int(o.get("bits", "282"))
    start, nlev = o.get("start", "1e-20"), int(o.get("levels", "4"))
    pb = C.Problem(D, bits=bits)
    lv = Levels(pb, nlev=nlev, maxeval=int(o.get("maxeval", "60")), verbose=int(o.get("verbose", "1")))
    X0 = pb.start(start)
    y = lv.Ei * mp.matrix([lv.mpv(v.mid()) for v in X0])
    hist, why = [], "converged or at the outer floor"
    t0 = time.time()
    try:
        lv.solve(0, y, hist)
    except Stop as e:
        why = str(e)
    sq = all(b["res"] <= max(100 * a["res"] ** 2, 2.0 ** (-(bits - 30))) for a, b in zip(hist, hist[1:])
             if a["res"] <= 1e-8)
    reach = min(h["dDelta"] for h in hist) <= 1e-30 and min(h["dP"] for h in hist) <= 1e-30
    ok = reach and sq
    out = dict(D=D, bits=bits, start=start, levels=nlev, pass_i=ok, reach=reach, squaring=sq, stop=why,
               dDelta=min(h["dDelta"] for h in hist), dP=min(h["dP"] for h in hist), nev=lv.nev,
               cpu_s=round(lv.cpu, 1), floors={str(k): float(v) for k, v in lv.floor.items()}, hist=hist,
               Delta_star=Ts.CONSTS["Delta"], time_s=round(time.time() - t0, 1))
    print(json.dumps({k: v for k, v in out.items() if k != "hist"}))
    if nlev == 1:
        print("T2b D %d bits %d, one level (control): %s" % (D, bits, "FIRES (i not reached)" if not ok else
                                                             "DOES NOT FIRE"))
    else:
        print("T2b D %d bits %d, %d levels from %s: (i) %s" % (D, bits, nlev, start, "PASS" if ok else "FAIL"))
    if "out" in o:
        json.dump(out, open("%s/t2b_D%d_b%d_s%s%s.json" % (o["out"], D, bits, start, "_L1" if nlev == 1 else ""),
                            "w"), indent=1)
    sys.exit(0 if (ok if nlev > 1 else not ok) else 1)


if __name__ == "__main__":
    main()
