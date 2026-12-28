"""far_box_factor.py: the factor the sup step of the box lemma costs, sup / node maximum, for B = Bg x node maximum on the ellipse rho (far_box_plan.box_from_nodes, best d).
    far_box_factor.py [--mutate=noB]     table over N, rho, Bg; exit 1 when a check fails (the factor of the 41-node run at rho 7 and Bg 1e9 is 1.15 to 1.2, rho 10 gives 1.116)"""
import sys

_argv = sys.argv; sys.argv = sys.argv[:1]
import far_box_plan as bp  # noqa: E402
sys.argv = _argv


MUT = "noB" if "--mutate=noB" in _argv else None


def best(N, rho, Bg):
    if MUT == "noB": Bg = 0.0
    return min((bp.box_from_nodes(1.0, 0.0, d, N, Bg, rho), d) for d in range(1, N))


def main():
    rows = [("N", "rho", "Bg", "d", "factor")]; ok = True
    for N in (13, 21, 25, 41):
        for rho in (3.0, 5.0, 7.0, 10.0):
            for Bg in (1.0, 1e2, 1e3, 1e4, 1e6, 1e9, 1e12):
                v, d = best(N, rho, Bg); rows.append((N, rho, f"{Bg:.0e}", d, f"{v:.4f}"))
    for r in rows: print("  ".join(f"{x:>7}" for x in r))
    v7, _ = best(41, 7.0, 1e9); v10, _ = best(41, 10.0, 1e9); v13, _ = best(13, 10.0, 1e9); v3, _ = best(41, 3.0, 1e4)
    for good, msg in ((1.10 < v10 < 1.13, f"N 41 rho 10 Bg 1e9: {v10:.4f} (the review's 1.116)"), (1.12 < v7 < 1.25, f"N 41 rho 7 Bg 1e9: {v7:.4f}"), (v13 > 2.5, f"N 13 rho 10 Bg 1e9: {v13:.3f} (the 13-node runs' 2.7)"), (1.14 < v3 < 1.16, f"N 41 rho 3 Bg 1e4: {v3:.4f} (the centre's ellipse, 5.2)")):
        print(("ok   " if good else "FAIL ") + msg); ok &= good
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
