"""Synthetic test of t2_levels.Levels (hp/trackb2/PLAN.md, #1148): G(y) = A e + Q(e, e), e = y - y*, with A's blocks and Q's sizes from
t2b_probe.py at D 1000 (raw I1148-mac/t2b/probe/probe_D1000.json). Nested levels against one level, from offsets s.

    python3 t2b_synth.py PROBE.json SEED S1,S2,... [QSCALE] [VERBOSE]

raw I1148-mac/t2b/synth: synth_q1.log (seed 1, QSCALE 1) and synth_q1e-6.log (QSCALE 1e-6), at t2_levels.py ad5da23b.
"""
import json, random, sys
import mpmath as mp
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import t2_levels as L

pr = json.load(open(sys.argv[1]))
M, Nu = 8, 17
rows = {"h1": [0, 1], "h3": [2, 3], "h5": [4, 5], "h7": [6, 7], "gauge": list(range(8, 16)), "phase": [16]}
cols = {"P1": [0, 1], "P3": [2, 3], "P5": [4, 5], "P7": [6, 7], "c0": list(range(8, 16)), "Delta": [16]}
rnd = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
mp.mp.dps = 96
A = mp.matrix(Nu, Nu)
for rn, ri in rows.items():
    for g, ci in cols.items():
        b = pr["blocks"]["%s|%s" % (rn, g)]
        for r in ri:
            for c in ci:
                A[r, c] = b * rnd.uniform(0.3, 1) * rnd.choice((-1, 1))
for i in range(8):  # gauge rows: c0 diagonal ~1
    A[8 + i, 8 + i] = 1 + rnd.uniform(0, 0.1)
# Q: q_h for an offset in group g of norm dy was measured; Q_r(u, v) for u, v in g scaled so |Q_h(e_g, e_g)| ~ |q_h|/dy^2
Q = [mp.matrix(Nu, Nu) for _ in range(Nu)]
gs = list(cols)
cg = {}
for g in gs:
    dy = pr["s"] * (2.58 if g.startswith("P") else (1 if g == "c0" else 1.645))
    cg[g] = {rn: pr["groups"][g]["q"][rn] / dy ** 2 for rn in rows}
for rn, ri in rows.items():
    for r in ri:
        for g1 in gs:
            for g2 in gs:
                c = mp.sqrt(cg[g1][rn] * cg[g2][rn]) / mp.sqrt(len(ri))
                for u in cols[g1]:
                    for v in cols[g2]:
                        Q[r][u, v] += c * rnd.gauss(0, 1) / mp.sqrt(len(cols[g1]) * len(cols[g2]))
qs = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0
for r in range(Nu):
    Q[r] = (Q[r] + Q[r].T) / 2 * qs
ystar = mp.matrix([rnd.uniform(0.5, 2) for _ in range(Nu)])


class Fake:
    M, Nu, bits = 8, 17, 282


class Syn(L.Levels):
    def ev(self, y):
        if self.nev >= self.maxeval:
            raise L.Stop("evaluation cap")
        self.nev += 1
        e = y - ystar
        G = A * e + mp.matrix([(e.T * Q[r] * e)[0] for r in range(Nu)])
        JG = A + mp.matrix([list((2 * Q[r] * e).T) for r in range(Nu)])
        return G, JG, {}

    def record(self, y, G):
        e = y - ystar
        return dict(res=float(max(abs(v) for v in G)), err=float(max(abs(v) for v in e)), nev=self.nev)


for s in [float(x) for x in sys.argv[3].split(",")]:
    for nlev in (4, 1):
        lv = Syn(Fake(), nlev=nlev, maxeval=400, verbose=int(sys.argv[5]) if len(sys.argv) > 5 else 0)
        lv.tol = mp.mpf(10) ** -70
        d = mp.matrix([rnd.uniform(-1, 1) for _ in range(Nu)])
        y0 = ystar + s * mp.matrix([d[i] * abs(ystar[i]) for i in range(Nu)])
        hist, why = [], "done"
        try:
            lv.solve(0, y0, hist)
        except L.Stop as e:
            why = str(e)
        print("s %.0e, %d level(s): final |e| %.2e, max|G| %.2e, %d evaluations, %d outer iterations (%s)" % (
            s, nlev, hist[-1]["err"], hist[-1]["res"], lv.nev, len(hist) - 1, why))
        sys.stdout.flush()
