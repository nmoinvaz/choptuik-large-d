"""Eigenvalues of the second derivation (fluid_css_comoving.py: comoving gauge, own equations, Chebyshev collocation) for a stored Hunter B solution:
no determinant is involved (the background is read by fluid_css_modes.build, as for the earlier counts).  usage: fluid_css_b_collocation.py SOL.json [N1,N2,..] [BITS]
Prints, per N, the eigenvalues with Re kappa > -0.6, |Im kappa| < 3 and |kappa| < 40, and the ones that agree between the two largest N within 1e-4 (converged)."""
import sys
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from flint import ctx
import fluid_css_comoving as cm
import fluid_css_core
fluid_css_core.use_precision()
import fluid_css_modes as fm

sol = sys.argv[1]
Ns = [int(t) for t in sys.argv[2].split(',')] if len(sys.argv) > 2 else [100, 160, 220]
ctx.prec = int(sys.argv[3]) if len(sys.argv) > 3 else 512
bg, s, r = fm.build(sol)
print('k', bg.k)
sets = []
for N in Ns:
    w, _, c, xn = cm.eigenvalues(bg, N)
    w = w[np.isfinite(w) & (np.abs(w) < 40)]
    sel = w[(w.real > -0.6) & (abs(w.imag) < 3)]
    sel = sel[np.argsort(-sel.real)]
    sets.append(sel)
    print('N', N, ' '.join('%.8f%+.3gi' % (z.real, z.imag) if abs(z.imag) > 1e-9 else '%.8f' % z.real for z in sel[:14]), flush=True)
conv = [z for z in sets[-1] if np.min(np.abs(sets[-2] - z)) < 1e-4 * max(1, abs(z)) and z.real > 0.3]
print('converged with Re kappa > 0.3 (N = %d against %d within 1e-4): %s' % (Ns[-1], Ns[-2], ' '.join('%.8f' % z.real if abs(z.imag) < 1e-9 else '%.8f%+.3gi' % (z.real, z.imag) for z in sorted(conv, key=lambda z: z.real))))
print('count of converged growing modes (Re kappa > 0.3): %d' % len(conv))
