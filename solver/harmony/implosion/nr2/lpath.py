"""Real-L continuation of nr2's collocation of the polar non-radial system, and the L = 0 spectrum.

L = l (l + 1) is a real parameter; the centre ansatz of colloc.py is f = xi^(l-1) F, g = xi^(l-1) G, h = xi^l H with the real
l(L) = (-1 + sqrt(1 + 4 L)) / 2 (colloc.build takes a float l), the coupling term -alpha S L g / xi uses L itself.  A path is
followed in float64 (a secant predictor picks the window; the default tracker takes the nearest eigenvalue that another resolution
reproduces to 1e-6, because the eigenvector-overlap tracker leaves the true curve at a crossing with a spurious one), and every point is
polished in arb (128 bits, real Newton on the eigenpair) at its own resolution.
  lpath.py follow --path A|B|U [--Np 151 --js 23] [--start LAM] [--Ls L1,L2,...] [--chunk 0/1] [--out FILE] [--tracking converged|overlap|nearest]
                  [--nopolish]     A: from L = 2 down to 0; B and U: from L = 0 up to 2 (B starts at the radial 0.72717, U at --start)
  lpath.py spectrum [--out FILE]            real spectrum vs L at three resolutions, converged flags
  lpath.py l0 [--n 3|5] [--mutate=coupling0|vzero|qshift|ell1]   the L = 0 spectrum, its block structure and the closed forms
  lpath.py arbcheck                         the arb assembly equals colloc.build in float64
Companions: lpath_controls.py (planted 2 x 2 families), lpath_tables.py, lpath_meet.py, lpath_pert.py, lpath_char.py, lpath_drift.py,
lpath_first.py and lpath_first_check.py (the first implementation's E at real L).
Mutations (controls): coupling0 (the coupling uses L + 0.01, the centre exponents keep L), vzero (the closed form uses 1.01 v0), qshift
(the closed form uses q + 0.01), ell1 (the centre scalings of l = 1 at L = 0).
"""
import sys, os, json, argparse, time
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np
import scipy.linalg as sla
import mpmath as mp
from flint import arb, arb_mat, ctx
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import colloc as C

AL = 0.2
RES3 = ((151, 23), (201, 31), (251, 38))          # D1 domains, xmax ~ 1.126


def ell_of_L(L):
    return (-1.0 + np.sqrt(1.0 + 4.0 * L)) / 2.0


def Lgrid():
    """L = 2 down to 0: steps 0.02 above 0.5, 0.01 below (0.5 itself is on the grid)"""
    top = [round(2.0 - 0.02 * i, 10) for i in range(76)]          # 2.00 ... 0.50
    low = [round(0.49 - 0.01 * i, 10) for i in range(50)]         # 0.49 ... 0.00
    return top + low


# ---- float64 pencil ----------------------------------------------------------------------------------------------------
def pencil(n, L, Np, js, mutate='', ell_scale=None):
    """A v = lam B v for the polar system at real L; the centre scalings use ell_scale (default l(L))."""
    ell = ell_of_L(L) if ell_scale is None else ell_scale
    if mutate == 'ell1':
        ell = 1.0
    A, B, xi, xmax = C.build(n, ell, Np, js, '')
    Lb = ell * (ell + 1.0)
    Lc = L + (0.01 if mutate == 'coupling0' else 0.0)
    if Lc != Lb:
        npos = len(xi)
        S = C.node_data(n, Np, js)[2]
        d = -(Lc - Lb) * AL * S / xi                     # c3G = -alpha S L / xi
        A[:npos, npos:2 * npos] += np.diag(d)
        A[npos:2 * npos, npos:2 * npos] -= np.diag(d)
    return A, B, xi


def eigpairs(A, B):
    sc = 1 / np.abs(A).max(axis=1)
    w, V = sla.eig(A * sc[:, None], B * sc[:, None])
    ok = np.isfinite(w) & (np.abs(w) < 1e3)
    w, V = w[ok], V[:, ok]
    V = V / np.linalg.norm(V, axis=0)
    return w, V


def kv_of(lam, q, v0):
    return -(lam - q + 1.0 + v0) / (q + v0)


def consts(n):
    P = C.profile(n)
    q = float(P.q)
    return q, (q - 1.0) / (3 * AL)


# ---- float64 tracking ---------------------------------------------------------------------------------------------------
def predict(lam_hist, L):
    """secant predictor from the last two (L, lam) points"""
    if len(lam_hist) >= 2:
        (L1, l1), (L2, l2) = lam_hist[-2], lam_hist[-1]
        return l2 + (l2 - l1) * (L - L2) / (L2 - L1)
    return lam_hist[-1][1]


def select(w, V, prev_v, pred, window, tracking, dref=None, tol_conv=1e-6):
    """Pick the tracked eigenpair among w (columns of V).  Returns (j, overlap, jn, reason): reason is None when a candidate was
    found.  tracking: 'converged' (needs dref, the distance to the other resolution), 'overlap', 'nearest' (to the predictor), and
    'nearest0' (the caller passes the previous value as pred: no predictor)."""
    cand = np.where(np.abs(w - pred) < window)[0]
    if len(cand) == 0:
        return None, 0.0, None, 'no eigenvalue within the window of the predictor'
    ovs = np.array([abs(np.vdot(prev_v, V[:, c])) for c in cand])
    jn = int(np.argmin(np.abs(w - pred)))                       # nearest eigenvalue to the predictor
    jo = int(cand[np.argmax(ovs)])                              # largest overlap among the candidates
    if tracking == 'converged':
        cc = [c for c in cand if dref[c] < tol_conv]
        if not cc:
            return None, 0.0, jn, 'no converged eigenvalue within the window'
        j = int(min(cc, key=lambda c: abs(w[c] - pred)))
    elif tracking == 'overlap':
        j = jo
    else:
        j = jn
    ov = float(abs(np.vdot(prev_v, V[:, j])))
    if ov < 0.9 and tracking in ('converged', 'overlap'):
        return None, ov, jn, f'overlap {ov:.3f} < 0.9'
    return j, ov, jn, None


def track(n, Np, js, Ls, lam0, tracking='converged', mutate='', window=0.08, tol_conv=1e-6, pen=None):
    """Follow the real eigenvalue starting near lam0 at Ls[0] through Ls (an ordered list).
    tracking = 'converged': among the eigenvalues within `window` of the secant predictor, only those that another resolution
               reproduces to tol_conv are candidates (a spurious eigenvalue moves with the resolution); the nearest to the predictor
               is taken;
               'overlap': the candidate (within the window) whose eigenvector has the largest overlap with the previous point's;
               'nearest': the eigenvalue nearest to the predictor.
    pen: optional family pen(L, Np, js) -> (A, B, xi) replacing the polar pencil.
    Returns a list of dicts with the eigenpair and the diagnostics of every point."""
    ref = (201, 31) if Np != 201 else (151, 23)
    out = []
    prev_v = None
    lam_hist = []
    for i, L in enumerate(Ls):
        pf = pen or (lambda L_, Np_, js_: pencil(n, L_, Np_, js_, mutate))      # pen(L, Np, js) -> (A, B, xi): another one-parameter family
        A, B, xi = pf(L, Np, js)
        w, V = eigpairs(A, B)
        Ar, Br, _ = pf(L, ref[0], ref[1])
        wr, _ = eigpairs(Ar, Br)
        dref = np.array([np.min(np.abs(wr - z)) for z in w])
        if prev_v is None:
            j = int(np.argmin(np.abs(w - lam0)))
            ov = 1.0
            jn = j
        else:
            pred = predict(lam_hist, L)
            j, ov, jn, why = select(w, V, prev_v, pred, window, tracking, dref, tol_conv)
            if why:
                out.append(dict(L=L, lost=True, reason=why, pred=float(pred)))
                break
        lam = w[j]
        if abs(lam.imag) > 1e-8 * max(1.0, abs(lam.real)):
            out.append(dict(L=L, lost=True, reason=f'eigenvalue is complex: {lam}'))
            break
        vv = V[:, j]
        ph = vv[np.argmax(np.abs(vv))]
        vv = (vv / ph).real if np.abs((vv / ph).imag).max() < 1e-7 else vv
        others = np.delete(w, j)
        dd = np.abs(others - lam)
        # nearest other converged eigenvalue (gap between two true eigenvalues) and nearest other of any kind
        dref_o = np.delete(dref, j)
        gap_conv = float(dd[dref_o < tol_conv].min()) if np.any(dref_o < tol_conv) else float('nan')
        out.append(dict(L=L, lam_float=float(lam.real), vec=vv, overlap=ov, gap=float(dd.min()), gap_conv=gap_conv,
                        near=[complex(z) for z in others[np.argsort(dd)[:3]]], conv_d=float(dref[j]),
                        nearest_differs=bool(jn != j), lost=False))
        prev_v = V[:, j]
        lam_hist.append((L, float(lam.real)))
    return out


# ---- arb assembly and polishing ------------------------------------------------------------------------------------------
class ArbSys:
    """colloc.build (form 'full') in arb, real, with ell and L as arb numbers.  Node data are cached per instance."""

    def __init__(self, n, Np, js, prec=128):
        ctx.prec = prec
        mp.mp.dps = 60
        P = C.profile(n, 40)
        self.n, self.Np, self.js, self.prec = n, Np, js, prec
        self.q = arb(mp.nstr(P.q, 50))
        xmax = 1 / mp.cos(mp.pi * js / Np)
        npos = (Np + 1) // 2
        self.npos = npos
        xi = [xmax * mp.cos(mp.pi * j / Np) for j in range(npos)]
        xi[js] = mp.mpf(1)
        vals = [P.at(x) for x in xi]
        A_ = lambda x: arb(mp.nstr(x, 50))
        self.xi = [A_(x) for x in xi]
        self.U = [A_(v[0]) for v in vals]; self.S = [A_(v[1]) for v in vals]
        self.Up = [A_(v[2]) for v in vals]; self.Sp = [A_(v[3]) for v in vals]
        self.xmax = A_(xmax)
        # Chebyshev nodes and the folded (even) differentiation matrix, in arb
        pi = arb.pi()
        x = [(pi * j / Np).cos() for j in range(Np + 1)]
        c = [2 if j in (0, Np) else 1 for j in range(Np + 1)]
        Df = [[arb(0)] * npos for _ in range(npos)]
        for i in range(npos):
            diag = arb(0)
            for j in range(Np + 1):
                if j == i:
                    continue
                dij = arb(c[i]) / c[j] * (-1) ** (i + j) / (x[i] - x[j])
                diag -= dij
                jj = j if j < npos else Np - j
                Df[i][jj] += dij / self.xmax
            Df[i][i] += diag / self.xmax
        self.Df = Df

    def matrices(self, L, ell, Lc=None):
        """A, B (arb_mat) for the coupling Lc (default L), scalings ell, at the node data of this grid"""
        ctx.prec = self.prec
        npos, js, q = self.npos, self.js, self.q
        al = arb(1) / 5
        Lc = L if Lc is None else Lc
        M = 3 * npos
        A = [arb(0)] * (M * M); Bm = [arb(0)] * (M * M)
        for i in range(npos):
            xi, U, S, Up, Sp = self.xi[i], self.U[i], self.S[i], self.Up[i], self.Sp[i]
            m = q * xi + U; nn = al * S
            a_ = m + nn; b_ = arb(0) if i == js else m - nn
            c1F = (1 - q) + Up; c1H = al * Sp * xi
            c3F = Sp + 2 * nn / xi
            c3H = (1 - q) * xi + al * (Up + 2 * U / xi) * xi
            c3G = -nn * Lc / xi
            c2G = (1 - q) + U / xi; c2H = nn
            ra, rb, rg = i, npos + i, 2 * npos + i
            for j in range(npos):
                dFij = self.Df[i][j] + ((ell - 1) / xi if i == j else 0)
                dHij = xi * self.Df[i][j] + (ell if i == j else 0)
                A[ra * M + j] += a_ * dFij; A[ra * M + 2 * npos + j] += a_ * dHij
                A[rb * M + j] += b_ * dFij; A[rb * M + 2 * npos + j] += -b_ * dHij
                A[rg * M + npos + j] += m * dFij
            A[ra * M + i] += c1F + c3F; A[ra * M + npos + i] += c3G; A[ra * M + 2 * npos + i] += c1H + c3H
            A[rb * M + i] += c1F - c3F; A[rb * M + npos + i] += -c3G; A[rb * M + 2 * npos + i] += c1H - c3H
            A[rg * M + npos + i] += c2G; A[rg * M + 2 * npos + i] += c2H
            Bm[ra * M + i] = arb(-1); Bm[ra * M + 2 * npos + i] = -xi
            Bm[rb * M + i] = arb(-1); Bm[rb * M + 2 * npos + i] = xi
            Bm[rg * M + npos + i] = arb(-1)
        return arb_mat(M, M, A), arb_mat(M, M, Bm), M


def arb_L(Lstr_or_float):
    """L as an exact decimal (the grid values are decimals), ell(L) in arb"""
    ctx.prec = 128
    L = arb(str(Lstr_or_float))
    ell = ((1 + 4 * L).sqrt() - 1) / 2
    return L, ell


def polish(A, B, M, lam0, v0, iters=6, tol='1e-33'):
    """Newton on the real eigenpair (A - lam B) v = 0, v_k = 1; returns lam (arb), last step, residual (arb), v (list of arb)."""
    k = int(np.argmax(np.abs(v0)))
    v = [arb(float(z / v0[k])) for z in v0]
    lam = arb(float(lam0))
    last = None
    for it in range(iters):
        R = A - lam * B
        vv = arb_mat(M, 1, v)
        res = R * vv
        Bv = B * vv
        Mx = R
        ent = [Mx[i, j] for i in range(M) for j in range(M)]
        for i in range(M):
            ent[i * M + k] = -Bv[i, 0]
        y = arb_mat(M, M, ent).solve(-res)
        dl = y[k, 0]
        for j in range(M):
            if j != k:
                v[j] = v[j] + y[j, 0]
        lam = lam + dl
        last = abs(dl.mid())
        if last < arb(tol):
            break
    R = A - lam * B
    res = R * arb_mat(M, 1, v)
    resn = max(abs(res[i, 0].mid()) for i in range(M))
    return lam.mid(), last, resn, v


def lam_str(a, d=34):
    return a.str(d, radius=False)


# ---- commands -----------------------------------------------------------------------------------------------------------
def start_value(path, n=3):
    # path A: the l = 1 zero at L = 2 (down); path B: the radial zero 0.72717 at L = 0 (up); path U: up from --start at L = 0
    return 0.7188230980 if path == 'A' else 0.7271690448


def cmd_follow(a):
    n = a.n
    Ls = Lgrid() if a.path == 'A' else Lgrid()[::-1]
    if a.path != 'A':
        Ls = [0.0] + [x for x in Ls if x != 0.0]
    if a.Ls:
        Ls = [float(x) for x in a.Ls.split(',')]
    t0 = time.time()
    lam_start = a.start if a.start is not None else start_value(a.path, n)
    tr = track(n, a.Np, a.js, Ls, lam_start, a.tracking, a.mutate)
    nl = [i for i, d in enumerate(tr) if d.get('lost')]
    print(f'float tracking {a.tracking}: {len(tr)} points, {len(nl)} lost, {time.time() - t0:.1f} s', flush=True)
    for i in nl:
        print('  LOST at L =', tr[i]['L'], tr[i]['reason'], flush=True)
    good = [d for d in tr if not d.get('lost')]
    ch, nch = (int(x) for x in a.chunk.split('/'))
    idx = [i for i in range(len(good)) if i % nch == ch]
    q, v0 = consts(n)
    S = None
    out = open(a.out, 'a') if a.out else None
    for i in idx:
        d = good[i]
        L = d['L']
        rec = dict(path=a.path, start=lam_start, tracking=a.tracking, Np=a.Np, js=a.js, L=L, lam_float=d['lam_float'], overlap=d['overlap'],
                   gap=d['gap'], gap_conv=d['gap_conv'], conv_d=d['conv_d'], near=[[z.real, z.imag] for z in d['near']],
                   nearest_differs=d['nearest_differs'])
        if not a.nopolish:
            if S is None:
                S = ArbSys(n, a.Np, a.js)
            Lb, ellb = arb_L(L)
            A, B, M = S.matrices(Lb, ellb)
            t = time.time()
            lam, step, resn, v = polish(A, B, M, d['lam_float'], d['vec'])
            rec.update(lam=lam_str(lam), newton_step=float(step), resid=float(resn), secs=time.time() - t)
        ell = float(ell_of_L(L))
        rec.update(ell=ell, k_s=ell - 1.0, k_v=kv_of(d['lam_float'], q, v0))
        line = json.dumps(rec)
        if out:
            out.write(line + '\n'); out.flush()
        else:
            print(line, flush=True)
    print('done', len(idx), 'points,', f'{time.time() - t0:.1f} s', flush=True)


def cmd_arbcheck(a):
    """arb assembly equals colloc.build"""
    n = a.n
    for (Np, js) in ((101, 15), (151, 23)):
        S = ArbSys(n, Np, js)
        for L in ('0', '0.3', '2'):
            Lb, ellb = arb_L(L)
            A, B, M = S.matrices(Lb, ellb)
            Af, Bf, xi = pencil(n, float(L), Np, js)
            dA = max(abs(float(A[i, j].mid()) - Af[i, j]) / max(1.0, abs(Af[i, j])) for i in range(M) for j in range(M))
            dB = max(abs(float(B[i, j].mid()) - Bf[i, j]) for i in range(M) for j in range(M))
            print(f"N' {Np} L {L}: max rel |A_arb - A_float| = {dA:.2e}, |B| = {dB:.2e}")
            assert dA < 1e-9 and dB < 1e-12
    print('ARB ASSEMBLY MATCHES colloc.build')


def cmd_spectrum(a):
    """real spectrum above lam_min vs L, at three resolutions; an eigenvalue is converged when each of the other two resolutions
    has one within tol"""
    n = a.n
    Ls = [0.0, 0.01, 0.02, 0.03, 0.05, 0.075, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.6, 0.8, 1.0, 1.25, 1.5, 1.75, 2.0]
    rows = []
    for L in Ls:
        ws = []
        for (Np, js) in RES3:
            A, B, xi = pencil(n, L, Np, js)
            w, V = eigpairs(A, B)
            w = w[(np.abs(w) < 4)]
            ws.append(w[np.argsort(-w.real)])
        ref = ws[1]
        res = []
        for z in ref[(ref.real > a.lam_min) & (np.abs(ref.imag) < 1e-8)]:
            d = [np.min(np.abs(w - z)) for w in (ws[0], ws[2])]
            res.append((float(z.real), float(max(d))))
        rows.append(dict(L=L, eig=res))
        print(f'L = {L:5.3f}  ' + '  '.join(f'{lam:.6f}{"" if dd < a.tol else "*"}' for lam, dd in res), flush=True)
    if a.out:
        json.dump(rows, open(a.out, 'w'))
    print(f'(* = not converged: the nearest eigenvalue of another resolution is more than {a.tol} away)')


def cmd_l0(a):
    """The L = 0 pencil: block structure, closed forms, classification of the eigenvectors.  Float64 at four resolutions (the
    eigenvalues with Re lam > 0.5 are well conditioned; those below are limited by float64 rounding), then arb: the determinant
    identity det(A - lam B) = det(radial block) det(tangential block) at sample lam, and polished eigenpairs."""
    n = a.n
    q, v0 = consts(n)
    v0c = v0 * (1.01 if a.mutate == 'vzero' else 1.0)
    qc = q + (0.01 if a.mutate == 'qshift' else 0.0)
    ell_scale = 1.0 if a.mutate == 'ell1' else 0.0
    ok = True
    print(f'q = {q:.15f}  v0 = {v0:.15f}  2q-1 = {2 * q - 1:.15f}  q+v0 = {q + v0:.15f}  q-1-v0 = {q - 1 - v0:.15f}')
    # closed form of the tangential family g ~ xi^(l-1+2j): lam = q - 1 - v0 - (q + v0)(l - 1 + 2j)
    # the claim under test: g = xi^(-1) G, G even, so k_v = -1 + 2j (vzero and qshift mutate the formula, ell1 and coupling0 the matrix)
    forms = [qc - 1 - v0c - (qc + v0c) * (-1.0 + 2 * j) for j in range(4)]
    print('closed form lam_j = q - 1 - v0 - (q + v0)(2j - 1):', ' '.join(f'{x:.12f}' for x in forms))
    if ell_scale != 0.0:
        print(f'(the matrix uses the centre scalings l = {ell_scale}: its tangential eigenvalues should be q - 1 - v0 - (q + v0)(l - 1 + 2j) = '
              + ' '.join(f'{q - 1 - v0 - (q + v0) * (ell_scale - 1.0 + 2 * j):.12f}' for j in range(3)) + ')')
    import radial_check as RCk
    for (Np, js) in RES3 + ((101, 15),):
        A, B, xi = pencil(n, 0.0, Np, js, a.mutate, ell_scale=ell_scale)
        npos = len(xi)
        w, V = eigpairs(A, B)
        sel = (np.abs(w) < 20) & (w.real > -1.1)
        w, V = w[sel], V[:, sel]
        o = np.argsort(-w.real); w, V = w[o], V[:, o]
        fh = np.r_[0:npos, 2 * npos:3 * npos]; g = np.r_[npos:2 * npos]
        rows_fh = np.r_[0:2 * npos]; rows_g = np.r_[2 * npos:3 * npos]
        wr, _ = eigpairs(A[np.ix_(rows_fh, fh)], B[np.ix_(rows_fh, fh)])
        wt, _ = eigpairs(A[np.ix_(rows_g, g)], B[np.ix_(rows_g, g)])
        wr = wr[(np.abs(wr) < 20) & (wr.real > -1.1)]; wt = wt[(np.abs(wt) < 20) & (wt.real > -1.1)]
        union = np.r_[wr, wt]
        dist = np.array([np.min(np.abs(union - z)) for z in w])
        cross = float(np.abs(A[np.ix_(rows_fh, g)]).max()), float(np.abs(A[np.ix_(rows_g, fh)]).max())
        hi = w.real > 0.5
        print(f"\nN' {Np} js {js}: {len(w)} eigenvalues with Re > -1.1; coupling blocks |A[(F,H), G]| = {cross[0]:.2e}, "
              f"|A[G, (F,H)]| = {cross[1]:.2e}; distance to the union of the blocks' spectra: Re > 0.5: {dist[hi].max():.2e}, "
              f"all: {dist.max():.2e}")
        print(f"{'lam':>16} {'|FH|/|G|':>10}  block        d_tang  d_rad")
        for z, vcol in zip(w, V.T):
            nfh = np.linalg.norm(vcol[fh]); ng = np.linalg.norm(vcol[g])
            dt = np.min(np.abs(wt - z)) if len(wt) else np.inf
            dr = np.min(np.abs(wr - z)) if len(wr) else np.inf
            print(f"{z.real:16.10f}{('%+.1e' % z.imag) if abs(z.imag) > 1e-9 else '':>10} {nfh / ng:10.2e}  "
                  f"{'tangential' if dt < dr else 'radial-block':12s} {dt:.1e} {dr:.1e}")
        rr = RCk.build_radial(n, Np, js)
        scl = 1 / np.abs(rr[0]).max(axis=1)
        wrad = sla.eig(rr[0] * scl[:, None], rr[1] * scl[:, None], right=False)
        wrad = wrad[np.isfinite(wrad) & (np.abs(wrad) < 3) & (wrad.real > -0.6)]
        print('  radial_check (f = xi F, regular by construction):', ' '.join(f'{z.real:.10f}' for z in wrad[np.argsort(-wrad.real)]))
        print('  radial block of the L = 0 pencil               :', ' '.join(f'{z.real:.10f}' for z in wr[np.argsort(-wr.real)][:5]),
              ' (the 0.95 one is not in radial_check)')
        dt0 = min(abs(wt - forms[0])); dt1 = min(abs(wt - forms[1]))
        print(f'  tangential block j = 0: distance to the closed form {forms[0]:.12f}: {dt0:.2e};  j = 1 ({forms[1]:.12f}): {dt1:.2e}')
        ok &= bool(dist[hi].max() < 1e-9) and bool(dt0 < 1e-9) and bool(dt1 < 1e-8)   # the same rule for the run and for every control
    # ---- arb: determinant identity and polished eigenpairs at N' = 101, 151, 201
    print('\n--- arb (128 bits)')
    lams = [arb('0.3'), arb('-0.4'), arb('1.7'), arb('2.9'), arb('-1.3')]
    for (Np, js) in ((101, 15), (151, 23), (201, 31)):
        S = ArbSys(n, Np, js)
        ell0 = arb(ell_scale)
        Lc = arb('0.01') if a.mutate == 'coupling0' else arb(0)
        Am, Bm, M = S.matrices(arb(0), ell0, Lc)
        npos = S.npos
        fh = list(range(npos)) + list(range(2 * npos, 3 * npos)); gg = list(range(npos, 2 * npos))
        sub = lambda X, rows, cols: arb_mat(len(rows), len(cols), [X[i, j] for i in rows for j in cols])
        exact = lambda X: arb_mat(M, M, [X[i, j].mid() for i in range(M) for j in range(M)])      # the entries as exact numbers
        worst = 0.0
        ctx.prec = 640
        Am0, Bm0 = exact(Am), exact(Bm)
        for lam in lams:
            lam = arb(lam.str(30, radius=False))
            Rm = Am0 - lam * Bm0
            d_full = Rm.det()
            d_rad = sub(Rm, list(range(2 * npos)), fh).det()
            d_tan = sub(Rm, list(range(2 * npos, 3 * npos)), gg).det()
            # the column permutation (F, G, H) -> (F, H, G) has sign (-1)^(npos^2)
            sgn = -1 if (npos % 2) else 1
            rel = abs(float(((d_full - sgn * d_rad * d_tan) / d_full).mid()))
            worst = max(worst, rel)
        ctx.prec = S.prec
        print(f"N' {Np}: det(A - lam B) = (+-) det(radial block) det(tangential block) at lam = 0.3, -0.4, 1.7, 2.9, -1.3 "
              f"(640 bits): worst relative difference {worst:.2e}")
        if a.mutate == '':
            ok &= worst < 1e-25
        else:
            ok &= worst < 1e-25                                         # the control must fail this
        if a.mutate != '':
            continue
        # polished eigenpairs of the full L = 0 pencil
        Af, Bf, xi = pencil(n, 0.0, Np, js)
        wf, Vf = eigpairs(Af, Bf)
        qa = S.q
        v0a = (qa - 1) / (3 * arb(1) / 5)
        targets = [(f'tangential j={jj}', forms[jj]) for jj in range(3)]
        if n == 3:
            targets += [('radial', 1.0), ('radial', 0.7271690448), ('radial', 0.0), ('radial', -0.2768154631)]
        for name, z0 in targets:
            j = int(np.argmin(np.abs(wf - z0)))
            vcol = Vf[:, j]
            vcol = (vcol / vcol[np.argmax(np.abs(vcol))]).real
            try:
                lam, step, resn, v = polish(Am, Bm, M, wf[j].real, vcol, iters=7, tol='1e-36')
            except ZeroDivisionError:
                print(f"  N' {Np} {name:15s} Newton step singular from the float start {wf[j].real:.10f}")
                continue
            nfh = max(abs(v[i].mid()) for i in fh); ng = max(abs(v[i].mid()) for i in gg)
            ex = ''
            if name.startswith('tangential'):
                jj = int(name[-1])
                cf = qa - 1 - v0a - (qa + v0a) * (ell0 - 1 + 2 * jj)
                ex = f'  |lam - (q-1-v0-(q+v0)(2j-1))| = {float(abs(lam - cf).mid()):.2e}'
            print(f"  N' {Np} {name:15s} lam = {lam_str(lam, 30)}  last step {float(step):.1e}  max|(F,H)|/max|G| = "
                  f"{float(nfh / ng):.2e}{ex}")
            if name == 'tangential j=0':
                ok &= float(nfh / ng) < 1e-8
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('cmd', choices=['follow', 'spectrum', 'l0', 'arbcheck'])
    ap.add_argument('--n', type=int, default=3)
    ap.add_argument('--path', default='A'); ap.add_argument('--Np', type=int, default=151); ap.add_argument('--js', type=int, default=23)
    ap.add_argument('--chunk', default='0/1'); ap.add_argument('--out', default='')
    ap.add_argument('--tracking', default='converged'); ap.add_argument('--nopolish', action='store_true')
    ap.add_argument('--mutate', default='')
    ap.add_argument('--start', type=float, default=None); ap.add_argument('--Ls', default='')
    ap.add_argument('--lam_min', type=float, default=0.1); ap.add_argument('--tol', type=float, default=1e-6)
    a = ap.parse_args()
    if a.cmd == 'follow':
        cmd_follow(a)
    elif a.cmd == 'arbcheck':
        cmd_arbcheck(a)
    elif a.cmd == 'spectrum':
        cmd_spectrum(a)
    elif a.cmd == 'l0':
        ok = cmd_l0(a)
        print('L = 0 CHECKS PASS' if ok else ('L = 0 CHECK FAILED' + (' (control fired)' if a.mutate else '')))
        sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
