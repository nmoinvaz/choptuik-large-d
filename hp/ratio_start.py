"""ratio_start.py STATE OUT FROM_K NEW_K RK: p1's odd harmonics FROM_K..NEW_K set from the one below by the complex ratio
rho = z(RK) / z(RK - 2), z(k) = a_k + i b_k (cos and sin coefficients; the phase turns smoothly with k); every harmonic above
NEW_K is cleared, so the state is a start for kfreeze NEW_K. Other fields unchanged.
--ref=A.npz[,B.npz] (rho beyond k 37 is rho(37), the references' grid top being aliased): rho(k) is the ratio z(k+2)/z(k) of the all-free state A at each k (D_A), and with B (D_B) log rho is carried
linearly in D to the state's own D: rho = rho_A (rho_A / rho_B) ** ((D_A - D) / (D_B - D_A)); RK is then ignored.
--mutate: rho conjugated (the start must then be worse than the unmodified one)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, mpmath as mp
from octo_corrector import load_o, save_o
from pinning import band_coeffs, band_field
a = [x for x in sys.argv[1:] if not x.startswith("--")]
ref = [x[6:] for x in sys.argv[1:] if x.startswith("--ref=")]
st, out, fk, nk, rk = a[0], a[1], int(a[2]), int(a[3]), int(a[4])
z8, meta = load_o(st); M = int(meta["M"])
ks = list(range(1, M, 2))
p1 = [np.asarray(q)[:M] for q in z8]
cur = band_coeffs(p1[0], p1[1], M, ks, exact=True, rest=p1[2:])
c = {k: mp.mpc(*v) for k, v in zip(ks, cur)}
def spec(path):
    zz, mm = load_o(path); Mm = int(mm["M"]); pp = [np.asarray(q)[:Mm] for q in zz]
    kk = list(range(1, Mm, 2))
    return {k: mp.mpc(*v) for k, v in zip(kk, band_coeffs(pp[0], pp[1], Mm, kk, exact=True, rest=pp[2:]))}, mp.mpf(mm["D_str"])
with mp.workdps(60):
    rhok = None
    if ref:
        files = ref[0].split(",")
        sA, DA = spec(files[0]); DD = mp.mpf(meta["D_str"])
        sB, DB = spec(files[1]) if len(files) > 1 else (None, None)
        def rhok(k):
            k = min(k, 37)
            ra = sA[k] / sA[k - 2]
            return ra * (ra / (sB[k] / sB[k - 2])) ** ((DA - DD) / (DB - DA)) if sB else ra
    rho = c[rk] / c[rk - 2]
    if "--mutate" in sys.argv: rho = mp.conj(rho)
    new = {}
    for k in ks:
        if k < fk: continue
        new[k] = mp.mpc(0) if k > nk else c[k - 2] * (mp.conj(rhok(k)) if rhok and '--mutate' in sys.argv else rhok(k) if rhok else rho)
        c[k] = new[k]
    dco = [((new[k] - mp.mpc(*cur[(k - 1) // 2])).real, (new[k] - mp.mpc(*cur[(k - 1) // 2])).imag) for k in new]
    fld = band_field(dco, list(new), M, parts=8)
    print(f"rho {mp.nstr(rho, 6) if not rhok else 'per k from ' + ref[0]}; harmonics {fk}..{nk} from the one below; above {nk} cleared", flush=True)
    for k in range(max(fk - 2, 1), nk + 1, 2):
        print(f"  k {k}: |c| {mp.nstr(abs(c[k]), 4)}", flush=True)
z8n = [np.asarray(q).copy() for q in z8]
for q in range(8):
    z8n[q][:M] += fld[q]
save_o(out, z8n, dict(meta, kfreeze=nk, source=f"ratio_start {os.path.basename(st)}"))
