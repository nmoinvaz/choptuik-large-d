#!/usr/bin/env python3
"""The two tables of notes/SECOND_PROGRAM.md, from the CSVs of the second program and of the repository's programs.

  python3 second_program_tables.py [--data=DIR] [--mutate=limit|mode|order]
DIR holds the repository's ladder_law_solutions.csv and modes_by_solution.csv (default ../inner_conv/data; a solution that the second lacks gets a dash).
A limit passes if the difference is at most the sum of both programs' last changes in M and J, and one unit in the
last stored digit of the repository's. A mode passes if the difference is at most the largest
miss of the exact values 0, 1 and 2 in the second program's run. Exit 1 if one does not, if a count is not 2 n - 1,
or if the last row of a solution is not its finest run (most harmonics, then most powers).
Controls, exit 1: limit (one period moved by 1e-6), mode (one rate moved by 1e-3), order (a coarse run comes last)."""
import csv
import os
import sys
from decimal import Decimal, getcontext

getcontext().prec = 60; HERE = os.path.dirname(os.path.abspath(__file__)); opt = dict((v[2:].split("=", 1) + ["1"])[:2] for v in sys.argv[1:]); DATA = opt.get("data", os.path.join(HERE, "..", "inner_conv", "data")); mut = opt.get("mutate", ""); bad = 0
read = lambda p: list(csv.DictReader(open(p))); mine = {}; e1 = lambda x: f"{float(x):.1e}"
for v in read(os.path.join(HERE, "paper_review_phys_limits.csv")): mine.setdefault(int(v["solution"]), []).append(v)
theirs = {int(v["solution"]): v for v in read(os.path.join(DATA, "ladder_law_solutions.csv"))}
print("| n | period, second program | M | J | a | last change in M | in J | decimals that stand | repository's period | M | J | a | difference | A moved by | omega moved by |\n|" + "---|" * 15)
for n, rows in sorted(mine.items()):
    if mut == "order" and n == 8: rows = rows + rows[:1]
    dM = dJ = None; L = rows[-1]; R = theirs[n]
    if (int(L["M"]), int(L["J"])) != max((int(v["M"]), int(v["J"])) for v in rows): bad += 1; print(f"FAIL: the last run of solution {n} is not its finest")
    for p, q in zip(rows, rows[1:]):
        d = max(abs(Decimal(q["Delta"]) - Decimal(p["Delta"])), Decimal("1e-35"))      # 35 decimals are stored
        if p["M"] != q["M"]: dM = d
        else: dJ = d
    D = Decimal(L["Delta"]) + (Decimal("1e-6") if mut == "limit" and n == 2 else 0); err = max(v for v in (dM, dJ) if v is not None) if dM is not None else None
    stand = min(24, int(-(2 * err).log10())) if err else 6; diff = D - Decimal(R["Delta"]); room = (err or Decimal("1e-6")) + sum(abs(Decimal(R[k])) for k in ("Delta_change_at_last_M", "Delta_change_at_higher_J")) + Decimal(1).scaleb(-len(R["Delta"].split(".")[1])); ok = abs(diff) <= room; bad += not ok
    print(f"| {n} | {round(D, min(24, stand + 1))} | {L['M']} | {L['J']} | {L['a']} | {e1(dM) if dM is not None else '-'} | {e1(dJ) if dJ is not None else '-'} | {stand if err else '-'} | {round(Decimal(R['Delta']), min(24, stand + 1))} | {R['M']} | {R['J']} | {float(R['a']):.5f} | {float(diff):+.1e}{'' if ok else ' FAIL'} | {L['A_moved']} | {L['omega_moved']} |")
known = {}
for v in read(os.path.join(DATA, "modes_by_solution.csv")):
    if v["role"] == "above" and (v["precision"] == "dd" or v["solution"] == "2"): known.setdefault((int(v["solution"]), int(v["J"]), int(v["M"])), []).append(complex(float(v["re"]), float(v["im"])))
print("\n| n | J | M | a | winding number | growing modes | rate, second program | rate, repository | difference | repository's J, M | largest miss of 0, 1, 2 |\n|" + "---|" * 11)
for v in read(os.path.join(HERE, "paper_review_phys_modes.csv")):
    n = int(v["solution"]); z = [complex(x.replace("i", "j")) for x in v["eigenvalues"].split()]; miss = max(min(abs(x - e) for x in z) for e in (0, 1, 2)); grow = [x for x in z if x.real > 0.01 and abs(x - 1) > 0.05]
    run = max((k for k in known if k[0] == n), default=None); first = True
    if len(grow) != 2 * n - 1 or v["winding"] not in ("", f"{2 * n + 1:.6f}"): bad += 1; print("FAIL: the count")
    for x in grow:
        if x.imag < 0: continue
        if mut == "mode" and n == 3 and x.imag > 2: x += 1e-3
        y = min(known[run], key=lambda q: abs(q - x)) if run else None; y = None if y is None or abs(y - x) > 0.1 else y; ok = y is None or abs(y - x) <= miss; bad += not ok; t = lambda c: f"{c.real:.7f}" + (f" +- {abs(c.imag):.7f} i" if abs(c.imag) > 1e-4 else "")
        head = f"| {n} | {v['J']} | {v['M']} | {v['a']} | {v['winding'][:4] or 'running'} | {len(grow)}" if first else "| | | | | |"; first = False
        print(f"{head} | {t(x)} | {t(y) if y is not None else '-'} | {f'{abs(y - x):.0e}' if y is not None else '-'}{'' if ok else ' FAIL'} | {f'{run[1]}, {run[2]}' if run else '-'} | {miss:.0e} |")
print(f"\n{bad} failures", file=sys.stderr); sys.exit(1 if bad else 0)
