"""CSV table of stored solutions (JSON files of fluid_css_solve / fluid_css_hunter), 22 digits, plus kappa from a
fluid_css_modes.table JSON if given.

    python3 fluid_css_tables.py DIR OUT.csv [KAPPA.json ...]

Columns: k; y_z = z_s / sqrt(k) (z_s = a x / alpha at the sonic point, the speed of the lines x = const relative to the
static observers); y_r = r_s / (sqrt(k) tau_c) (r_s the areal radius of the sonic point, tau_c the proper time of the centre
left until the singularity); V_s, w_s = 4 pi r_s^2 rho_s, 2 m_s / r_s, alpha_s / alpha_c at the sonic point; R0 = 4 pi rho_c
tau_c^2 and R0_N = R0 / 2 = 2 pi G rho_c tau_c^2 (the Newtonian R0 of larson_penston); rho_s / rho_c; kappa (growing modes
with a small constraint residual, finest resolution) and the gauge mode kappa = 1 as found.
"""
import sys
import glob
import json
import os
import csv
import mpmath as mp

mp.mp.dps = 40


def main():
    d, out = sys.argv[1], sys.argv[2]
    kap = {}
    for f in sys.argv[3:]:
        for r in json.load(open(f)):
            kap[str(mp.nstr(mp.mpf(r['k']), 8))] = r
    rows = []
    for f in sorted(glob.glob(os.path.join(d, 'k*.json')), key=lambda f: float(json.load(open(f))['k'])):
        j = json.load(open(f))
        k = mp.mpf(j['k'])
        q = mp.mpf(j['qs'])
        row = dict(k=mp.nstr(k, 8), y_z=mp.nstr(mp.mpf(j['ys_z']), 22), y_r=mp.nstr(mp.mpf(j['ys_x']), 22),
                   z_s=mp.nstr(mp.mpf(j['zs']), 22), V_s=mp.nstr(mp.mpf(j['Vs']), 16), w_s=mp.nstr(mp.mpf(j['ws']), 16),
                   compactness_s=mp.nstr(1 - 1 / q, 12), alpha_s_over_alpha_c=mp.nstr(mp.mpf(j['alpha_s']), 12),
                   R0=mp.nstr(mp.mpf(j['R0']), 20), R0_N=mp.nstr(mp.mpf(j['R0']) / 2, 20),
                   rho_s_over_rho_c=mp.nstr(mp.mpf(j['Rs_sonic']) / mp.mpf(j['R0']), 12))
        r = kap.get(mp.nstr(k, 8))
        if r:
            row['kappa_gauge'] = '%.9f' % r['gauge_b']
            row['kappa_growing'] = ' '.join('%.9f' % g for g in r['growing_b'])
            row['kappa_growing_coarser_N'] = ' '.join('%.9f' % g for g in r['growing_a'])
            row['index_1_over_kappa'] = ' '.join('%.6f' % (1 / g) for g in r['growing_b'])
        rows.append(row)
    keys = []
    for r in rows:
        for kk in r:
            if kk not in keys:
                keys.append(kk)
    with open(out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    print(open(out).read())


if __name__ == '__main__':
    main()
