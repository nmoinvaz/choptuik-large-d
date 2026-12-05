#!/usr/bin/env python3
"""Sets p1's harmonics k of an M 48 form-S state to posted values (hats) and nothing else (#1161, D 100000).

The hats are the far rows of I1161-mm5/refit_d100000.csv: each harmonic's two coefficients times sqrt(n), n = D - 2, as
form_s.scale_s scales p1. They replace the state's own held values in p1's samples (pinning.band_coeffs, all eight parts,
160 digits; the shift is added to the samples as in patch_held2.py, so every other harmonic moves only by the samples'
re-rounding to eight doubles, 1e-134). The written state is a solution of nothing: the other unknowns have not followed
the shift, so a release_ls started on it takes a full step first. hats_reconverge.py solves the held system at the new
values.

    python3 patch_hats.py HP STATE OUT HATS.csv --k=15,17,19 [--kind=far] [--mutate=k17] [--self] [--no_old_check]

--kind: the CSV rows used (far, or heldout for a rehearsal at a D whose released value is known). The row for each k must
  exist once, at target_D equal to the state's D.
--no_old_check: the state's own value of each harmonic is checked against the CSV's patch_vs_hat (the relative distance
  of the start patch from the hat), to 1e-3 of it. That is the check that the state is the start the refit used and that
  the sqrt(n) scale agrees. Skip it for a state whose held values are not that patch.
--self: the control; the hats are the state's own coefficients (no CSV). The written state must equal the input in every
  array, byte for byte or else to the re-rounding.
--mutate=k17: the control; that harmonic's written a-coefficient is moved by 1e-12 after the hats are read, which the
  check against the hats must catch (exit 1, nothing written).

Exit 1 when a written hat differs from the CSV by more than 1e-100, another harmonic moved by more than 1e-100, an array
outside p1's samples changed, or the old-value check fails."""
import csv
import os
import sys

BAR = "1e-100"


def main(argv):
    pos = [a for a in argv if not a.startswith("--")]
    flags = dict((a[2:].split("=", 1) + ["1"])[:2] for a in argv if a.startswith("--"))
    hp, path, out = pos[:3]
    csvp = pos[3] if len(pos) > 3 else None
    sys.path.insert(0, hp)
    import numpy as np
    import mpmath as mp
    from octo_corrector import load_o, save_o
    from pinning import band_coeffs

    mp.mp.dps = 160
    HK = [int(k) for k in flags["k"].split(",")]
    z8, meta = load_o(path)
    M = int(meta["M"])
    ALL = list(range(1, M, 2))
    n = mp.mpf(meta["D_str"]) - 2

    def coeffs(z, ks):
        return band_coeffs(np.asarray(z[0])[:M], np.asarray(z[1])[:M], M, ks, exact=True,
                           rest=[np.asarray(p)[:M] for p in z[2:]])

    def dist(u, v):
        return mp.sqrt((u[0] - v[0]) ** 2 + (u[1] - v[1]) ** 2)

    old = coeffs(z8, HK)
    rows = {}
    if "self" in flags:
        hat = [list(ab) for ab in old]
    else:
        if csvp is None:
            raise SystemExit("no HATS.csv")
        want = int(mp.nint(mp.mpf(meta["D_str"])))
        for r in csv.DictReader(open(csvp)):
            if r["kind"] == flags.get("kind", "far") and int(r["k"]) in HK and int(float(r["target_D"])) == want:
                if int(r["k"]) in rows:
                    raise SystemExit(f"{csvp}: two {r['kind']} rows for k {r['k']} at D {want}")
                rows[int(r["k"])] = r
        miss = [k for k in HK if k not in rows]
        if miss:
            raise SystemExit(f"{csvp}: no {flags.get('kind', 'far')} row at target_D {want} for k {miss}")
        hat = [[mp.mpf(rows[k]["a_hat_sqrt_n"]) / mp.sqrt(n), mp.mpf(rows[k]["b_hat_sqrt_n"]) / mp.sqrt(n)] for k in HK]
    other_old = coeffs(z8, [k for k in ALL if k not in HK])
    put = [list(ab) for ab in hat]
    mut = flags.get("mutate")
    if mut:
        put[HK.index(int(mut[1:]))][0] += mp.mpf("1e-12")

    with mp.workdps(160):
        N = 2 * M
        p1 = [sum(mp.mpf(float(z8[q][j])) for q in range(8)) for j in range(M)]
        for j in range(M):
            th = 2 * mp.pi * j / N
            p1[j] += sum((put[i][0] - old[i][0]) * mp.cos(k * th) + (put[i][1] - old[i][1]) * mp.sin(k * th)
                         for i, k in enumerate(HK))
        new = [np.array(z8[q], dtype=float) for q in range(8)]
        for j in range(M):
            v = p1[j]
            for q in range(8):
                f = float(v)
                new[q][j] = f
                v -= mp.mpf(f)
    got = coeffs(new, HK)
    other_new = coeffs(new, [k for k in ALL if k not in HK])
    e_hat = max(max(abs(g[0] - h[0]), abs(g[1] - h[1])) for g, h in zip(got, hat))
    e_oth = max(max(abs(g[0] - f[0]), abs(g[1] - f[1])) for g, f in zip(other_new, other_old))
    outside = all(np.array_equal(new[q][M:], np.asarray(z8[q])[M:]) for q in range(8))
    same_bytes = all(np.array_equal(new[q], np.asarray(z8[q])) for q in range(8))

    print(f"D {mp.nstr(n + 2, 12)} ({os.path.basename(path)}), M {M}, harmonics {HK}, "
          f"{'the state own values' if 'self' in flags else os.path.basename(csvp) + ' ' + flags.get('kind', 'far') + ' rows'}")
    print(f"{'k':>3} {'|hat|':>10} {'|hat - state|':>14} {'rel(state, hat)':>16} {'csv patch_vs_hat':>17}")
    ok_old = True
    for i, k in enumerate(HK):
        rel = dist(old[i], hat[i]) / mp.sqrt(hat[i][0] ** 2 + hat[i][1] ** 2)
        pv = mp.mpf(rows[k]["patch_vs_hat"]) if rows and rows[k].get("patch_vs_hat") else None
        s = f"{k:>3} {mp.nstr(mp.sqrt(hat[i][0] ** 2 + hat[i][1] ** 2), 3):>10} {mp.nstr(dist(old[i], hat[i]), 3):>14} " \
            f"{mp.nstr(rel, 6):>16} {mp.nstr(pv, 6) if pv is not None else '-':>17}"
        if pv is not None and "no_old_check" not in flags:
            good = abs(rel - pv) <= mp.mpf("1e-3") * pv
            ok_old &= good
            s += "  " + ("ok" if good else "FAIL: the state's value is not the patch the refit used")
        print(s)
    bar = mp.mpf(BAR)
    print(f"check: written hats vs the CSV {mp.nstr(e_hat, 3)} (bar {BAR}), other harmonics moved {mp.nstr(e_oth, 3)} "
          f"(bar {BAR}), arrays outside p1's samples {'unchanged' if outside else 'CHANGED'}, "
          f"{'bytes identical to the input' if same_bytes else 'bytes differ from the input'}")
    if not (e_hat <= bar and e_oth <= bar and outside and ok_old):
        print("FAIL: the written state does not carry the hats")
        return 1
    if "self" in flags and not same_bytes:
        print("note: the state's own values written back differ in the re-rounding only")
    m = dict(meta)
    m["hats"] = f"harmonics {HK} from {os.path.basename(csvp) if csvp else 'self'} ({flags.get('kind', 'far')} rows)"
    m["patched_from"] = os.path.basename(path)
    save_o(out, new, m)
    print(f"saved {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
