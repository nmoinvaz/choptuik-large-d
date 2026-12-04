"""The fitted formulas for Delta(D) and gamma(D): coefficients, accuracy, and held-out check (the numbers in README.md).

    python3 ../formula.py            (from solver/data)

Delta(D) = Delta_inf + sum_k c_k / D^k  (degree 10, weighted, fitted on 10 <= D <= 30.2, final_fit.step_converged)
gamma(D) = 1/2       + sum_k g_k / D^k  (degree 10, gamma_inf fixed to 1/2, same points)
"""
import numpy as np

import series_digits
from final_fit import step_converged, weighted_series

FIT_MAX = 30.2


def selection():
    D, y, s, g = step_converged()
    m = (D >= 10) & (D <= FIT_MAX)
    return D, y, s, g, m, m & np.isfinite(g)


def fits():
    D, y, s, g, m, mg = selection()
    cD, chiD = weighted_series(1 / D[m], y[m], 1 / s[m], 10)
    cG, chiG = weighted_series(1 / D[mg], g[mg], np.ones(mg.sum()), 10, c0=0.5)
    return D, y, s, g, cD, chiD, cG


def table_inputs():
    """the two fits of fits() as series_digits wants them: (x, y, w, degree, fixed c0) for Delta and gamma, and the D where the rounding
    of the printed series is measured (the fit points and a grid on 10..FIT_MAX)"""
    D, y, s, g, m, mg = selection()
    grid = np.union1d(D[m], np.linspace(10, FIT_MAX, series_digits.GRID))
    return (1 / D[m], y[m], 1 / s[m], 10, None), (1 / D[mg], g[mg], np.ones(mg.sum()), 10, 0.5), grid


def main():
    D, y, s, g, cD, chiD, cG = fits()
    fD = lambda d: np.polyval(cD[::-1], 1 / np.asarray(d, float))
    fG = lambda d: np.polyval(cG[::-1], 1 / np.asarray(d, float))
    m = (D >= 10) & (D <= FIT_MAX)
    print(f"Delta: chi2/dof {chiD:.2f}, max |fit - data| on 10..{FIT_MAX}: {np.abs(fD(D[m]) - y[m]).max():.1e}")
    h = D > FIT_MAX
    if h.any():
        print(f"  held out D = {D[h].min():.2f}..{D[h].max():.2f}: max |series - data| {np.abs(fD(D[h]) - y[h]).max():.1e}")
    mg = m & np.isfinite(g)
    print(f"gamma: max |fit - data| on 10..{FIT_MAX}: {np.abs(fG(D[mg]) - g[mg]).max():.1e}")
    # c_k and g_k: the exact minimizer rounded to units that bound the rounding of the series, each with its spread (series_digits.py)
    res, Deval = series_digits.analyse_formula(table_inputs())
    cells = {name: series_digits.build_cells(res[name]) for name in series_digits.NAMES}
    print("\n" + "\n".join(series_digits.table_lines(cells)))
    print("\n".join(series_digits.summary_lines(series_digits.check_cells(cells, res, Deval))))
    for nterm in (2, 3, 4, 5):
        err = [np.abs(np.polyval(cD[:nterm][::-1], 1 / D[(D >= lo) & m]) - y[(D >= lo) & m]).max() for lo in (10, 20)]
        errg = [np.abs(np.polyval(cG[:nterm][::-1], 1 / D[(D >= lo) & mg]) - g[(D >= lo) & mg]).max() for lo in (10, 20)]
        print(f"first {nterm} terms: Delta max err D>=10 {err[0]:.1e}, D>=20 {err[1]:.1e}; gamma {errg[0]:.1e}, {errg[1]:.1e}")


if __name__ == "__main__":
    main()
