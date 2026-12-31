#!/usr/bin/env python3
"""echo_lower.py: do the pairs of growing modes of an echoing solution at D = infinity depend on a lower solution in one fixed way (notes/ECHO_LOWER.md, #1326)?

    echo_lower.py [check] [--mutate=shuffle]   writes echo_lower.csv; exit 1 unless the spread at a fixed dot is under half the step from one dot to the next

Data only, no solve.  Solution k has the pairs "dot" 1 to k - 1, counted from the lowest frequency (mode_tones_table.csv for solutions 2 to 12 and 15, and dots 10, 11 and
13 to 19 of solution 20 in mode_tones_solved_20.csv, whose ImL_unfolded already has omega_k taken off).  L is the growth rate, W = frequency - omega_k, and each solution's omega, half mean of F^2 (L2), A and shape
number come from solver/inner_conv/data/ladder_law_states.csv.  --mutate=shuffle moves every dot of the odd solutions down by one."""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__)); MUT = next((v[9:] for v in sys.argv[1:] if v.startswith("--mutate=")), "")


def rows(*p):
    with open(os.path.join(HERE, *p), newline="") as h: return list(csv.DictReader(h))


S = {int(q["solution"]): {n: float(q[v]) for n, v in (("omega", "omega"), ("L2", "half_mean_F2"), ("A", "A"), ("shape", "k"))} for q in rows("..", "inner_conv", "data", "ladder_law_states.csv")}
P = {}
for q in rows("mode_tones_table.csv"): P[int(q["solution"]), int(q["dot"])] = (float(q["growth_solved"]), float(q["freq_solved"]) - S[int(q["solution"])]["omega"])
for q in rows("mode_tones_solved_20.csv"): P[20, int(q["tone"])] = (float(q["growth"]), float(q["ImL_unfolded"]))
if MUT == "shuffle": P = {(k, d + (k % 2)): v for (k, d), v in P.items()}


def r_of(k): return math.sqrt(2 * S[k]["L2"])


def spread(values): return max(values) - min(values)


def main():
    out = [("kind", "name", "assignment", "solution_or_key", "dot", "value", "computed", "miss")]; bad = []
    for name, i in (("growth", 0), ("freq_minus_omega", 1)):
        worst = {}
        for how, key in (("dot", lambda k, d: d), ("distance", lambda k, d: k - d)):
            groups = {}
            for (k, d), v in P.items():
                if k in (6, 10, 15): groups.setdefault(key(k, d), []).append(v[i])
            s = [spread(g) for g in groups.values() if len(g) == 3]; worst[how] = max(s); out.append(("spread", name, how, "6 10 15", len(s), f"{max(s):.6f}", "", ""))
            print(f"{name}: largest spread over solutions 6, 10, 15 at a fixed {how:8s}: {max(s):.4f} ({len(s)} values)")
        gap = min(P[k, d + 1][i] - P[k, d][i] for k, d in P if k in (6, 10, 15) and (k, d + 1) in P and d + 1 < k)
        out.append(("gap", name, "neighbouring dots", "6 10 15", "", f"{gap:.6f}", "", ""))
        print(f"{name}: smallest step from one dot to the next: {gap:.4f}")
        if not worst["dot"] < gap / 2: bad.append(name)
    for label, f in (("lower_dot", lambda k, d: 2 + r_of(d) * (r_of(k) - r_of(d))), ("lower_distance", lambda k, d: 2 + r_of(k - d) * (r_of(k) - r_of(k - d))),
                     ("top_dot", lambda k, d: 2 + r_of(k) * math.sqrt(max(0.0, r_of(k) ** 2 - 2 * d)) - r_of(k) ** 2 + 2 * d)):
        for k in (6, 10, 15, 20):
            miss = []
            for d in sorted(d for kk, d in P if kk == k):
                if d >= k: continue
                v = f(k, d); miss.append(abs(v - P[k, d][0])); out.append(("formula", label, "growth", k, d, f"{v:.6f}", f"{P[k, d][0]:.6f}", f"{v - P[k, d][0]:+.6f}"))
            print(f"formula {label:14s} solution {k:2d}: largest miss of the growth {max(miss):.3f} over {len(miss)} pairs")
    # the pair at dot d taken from the top pair of solution d + 1, the lowest solution that has it
    for k in (6, 10, 15, 20):
        ds = [d for d in range(1, k - 1) if (k, d) in P and (d + 1, d) in P]
        for name, i in (("growth", 0), ("freq_minus_omega", 1)):
            for d in ds: out.append(("formula", "top_pair_of_dot_plus_1", name, k, d, f"{P[d + 1, d][i]:.6f}", f"{P[k, d][i]:.6f}", f"{P[d + 1, d][i] - P[k, d][i]:+.6f}"))
            print(f"top pair of solution dot + 1, solution {k:2d}: largest miss of the {name} {max(abs(P[d + 1, d][i] - P[k, d][i]) for d in ds):.3f} over {len(ds)} pairs")
    # a combination that depends on the lower solution m only: spread at fixed m over k, against the spread between different m
    combos = {"L-2": lambda k, m, L, W: L - 2, "W": lambda k, m, L, W: W, "freq-omega_m": lambda k, m, L, W: W + S[k]["omega"] - S[m]["omega"],
              "(L-2) r_m/r_k": lambda k, m, L, W: (L - 2) * r_of(m) / r_of(k), "(L-2) omega_k/omega_m": lambda k, m, L, W: (L - 2) * S[k]["omega"] / S[m]["omega"],
              "W omega_k/omega_m": lambda k, m, L, W: W * S[k]["omega"] / S[m]["omega"], "(L-2) A_m/A_k": lambda k, m, L, W: (L - 2) * S[m]["A"] / S[k]["A"],
              "W shape_m/shape_k": lambda k, m, L, W: W * S[m]["shape"] / S[k]["shape"]}
    for how, key in (("dot", lambda k, d: d), ("distance", lambda k, d: k - d)):
        for name, f in combos.items():
            groups = {}
            for (k, d), v in P.items():
                m = key(k, d)
                if k in (6, 10, 15) and 1 <= d < k and m in S: groups.setdefault(m, []).append(f(k, m, *v))
            full = {m: g for m, g in groups.items() if len(g) == 3}
            within = max(spread(g) for g in full.values()); between = spread([sum(g) / len(g) for g in full.values()]); q = within / between if between else float("inf")
            out.append(("combination", name, "m=" + how, "6 10 15", len(full), f"{within:.6f}", f"{between:.6f}", f"{q:.6f}"))
            print(f"m = {how:8s} {name:22s}: spread over k {within:8.4f}, range over m {between:8.4f}, ratio {q:.3f}")
    if not MUT:
        with open(os.path.join(HERE, "echo_lower.csv"), "w", newline="") as h: csv.writer(h, lineterminator="\n").writerows(out)
    print("PASS" if not bad else "FAIL: the dot does not tell the pairs apart: " + ", ".join(bad)); return int(bool(bad))


if __name__ == "__main__":
    sys.exit(main())
