// The LU of mode_dd.py's double-double block by its structure in the power j (#361), complex double-double throughout; built and called by mode_hlu.py.
//
// T = (L - z)^T ordered power by power, (h_0, k_0), (h_1, k_1), ..., is zero below its first block subdiagonal. As HessLU does in float64, the elimination takes
// one power's columns at a time, over the rows left from the step before and the rows of the next power, with partial pivoting; only those rows are held, so the
// determinant needs a few tens of MB. With keep the factors stay, for solves. The entries are read from L's blocks A, C, Q, d2, each given transposed, four
// float64 arrays (re_hi, re_lo, im_hi, im_lo); the radial scaling multiplies entry (row power b', column power b) by scale[b - b' + J1].
//
// Error-free transformations need -ffp-contract=off: two_prod calls std::fma itself.

#ifdef __AVX512F__
#include <immintrin.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>

namespace {

struct dd { double h, l; };

inline dd two_sum(double a, double b) { double s = a + b, v = s - a; return {s, (a - (s - v)) + (b - v)}; }
inline dd quick_sum(double a, double b) { double s = a + b; return {s, b - (s - a)}; }
inline dd two_prod(double a, double b) { double p = a * b; return {p, std::fma(a, b, -p)}; }
inline dd neg(dd a) { return {-a.h, -a.l}; }
inline dd add(dd a, dd b) {
    dd s = two_sum(a.h, b.h), t = two_sum(a.l, b.l);
    s.l += t.h; s = quick_sum(s.h, s.l); s.l += t.l; return quick_sum(s.h, s.l);
}
inline dd sub(dd a, dd b) { return add(a, neg(b)); }
inline dd mul(dd a, dd b) { dd p = two_prod(a.h, b.h); p.l += a.h * b.l + a.l * b.h; return quick_sum(p.h, p.l); }
inline dd mul_d(dd a, double b) { dd p = two_prod(a.h, b); p.l += a.l * b; return quick_sum(p.h, p.l); }
inline dd div(dd a, dd b) {
    double q1 = a.h / b.h; dd r = sub(a, mul_d(b, q1));
    double q2 = r.h / b.h; r = sub(r, mul_d(b, q2));
    double q3 = r.h / b.h; return add(quick_sum(q1, q2), {q3, 0.0});
}

struct cx { dd re, im; };
inline cx cmul(cx a, cx b) { return {sub(mul(a.re, b.re), mul(a.im, b.im)), add(mul(a.re, b.im), mul(a.im, b.re))}; }
inline cx csub(cx a, cx b) { return {sub(a.re, b.re), sub(a.im, b.im)}; }
inline cx reciprocal(cx a) {
    dd d = add(mul(a.re, a.re), mul(a.im, a.im));
    return {div(a.re, d), neg(div(a.im, d))};
}

// a row is 4 arrays of ncol doubles one after the other
inline cx get(const double *row, long ncol, long j) { return {{row[j], row[ncol + j]}, {row[2 * ncol + j], row[3 * ncol + j]}}; }
inline void put(double *row, long ncol, long j, cx v) { row[j] = v.re.h; row[ncol + j] = v.re.l; row[2 * ncol + j] = v.im.h; row[3 * ncol + j] = v.im.l; }

// y[lo:hi] -= sum_k l[k] x[k][lo:hi]; the sum is carried as (s, c) unnormalized and rounded once at the end.  With AVX-512 the four accumulators of 16 columns
// stay in registers over all k.
#ifdef __AVX512F__
#define TERM(sh, sl, th, tl, br, bs, bi, bt)                                                                                                            \
    {                                                                                                                                                  \
        const __m512d p1 = _mm512_mul_pd(arh, br), p2 = _mm512_mul_pd(aih, bi), p3 = _mm512_mul_pd(arh, bi), p4 = _mm512_mul_pd(aih, br);             \
        const __m512d e1 = _mm512_fmadd_pd(arl, br, _mm512_fmadd_pd(arh, bs, _mm512_fmsub_pd(arh, br, p1)));                                          \
        const __m512d e2 = _mm512_fmadd_pd(ail, bi, _mm512_fmadd_pd(aih, bt, _mm512_fmsub_pd(aih, bi, p2)));                                          \
        const __m512d e3 = _mm512_fmadd_pd(arl, bi, _mm512_fmadd_pd(arh, bt, _mm512_fmsub_pd(arh, bi, p3)));                                          \
        const __m512d e4 = _mm512_fmadd_pd(ail, br, _mm512_fmadd_pd(aih, bs, _mm512_fmsub_pd(aih, br, p4)));                                          \
        __m512d u = _mm512_sub_pd(sh, p1), v = _mm512_sub_pd(u, sh);                                                                                   \
        __m512d q = _mm512_sub_pd(_mm512_sub_pd(sh, _mm512_sub_pd(u, v)), _mm512_add_pd(p1, v));                                                       \
        sh = _mm512_add_pd(u, p2); v = _mm512_sub_pd(sh, u);                                                                                           \
        q = _mm512_add_pd(q, _mm512_add_pd(_mm512_sub_pd(u, _mm512_sub_pd(sh, v)), _mm512_sub_pd(p2, v)));                                             \
        sl = _mm512_add_pd(sl, _mm512_add_pd(_mm512_sub_pd(q, e1), e2));                                                                               \
        u = _mm512_sub_pd(th, p3); v = _mm512_sub_pd(u, th);                                                                                           \
        q = _mm512_sub_pd(_mm512_sub_pd(th, _mm512_sub_pd(u, v)), _mm512_add_pd(p3, v));                                                               \
        th = _mm512_sub_pd(u, p4); v = _mm512_sub_pd(th, u);                                                                                           \
        q = _mm512_add_pd(q, _mm512_sub_pd(_mm512_sub_pd(u, _mm512_sub_pd(th, v)), _mm512_add_pd(p4, v)));                                             \
        tl = _mm512_add_pd(tl, _mm512_sub_pd(_mm512_sub_pd(q, e3), e4));                                                                               \
    }

static inline void round_store(double *hi, double *lo, __mmask8 m, __m512d sh, __m512d sl) {
    const __m512d s = _mm512_add_pd(sh, sl), v = _mm512_sub_pd(s, sh);
    _mm512_mask_storeu_pd(hi, m, s);
    _mm512_mask_storeu_pd(lo, m, _mm512_add_pd(_mm512_sub_pd(sh, _mm512_sub_pd(s, v)), _mm512_sub_pd(sl, v)));
}

void update(double *y, double *const *x, const cx *l, long nk, long ncol, long lo, long hi) {
    for (long c = lo; c < hi; c += 16) {
        const long w = std::min(16L, hi - c);
        const __mmask8 m0 = w >= 8 ? 0xff : (1u << w) - 1, m1 = w >= 16 ? 0xff : w > 8 ? (1u << (w - 8)) - 1 : 0;
        __m512d srh0 = _mm512_maskz_loadu_pd(m0, y + c), srh1 = _mm512_maskz_loadu_pd(m1, y + c + 8);
        __m512d srl0 = _mm512_maskz_loadu_pd(m0, y + ncol + c), srl1 = _mm512_maskz_loadu_pd(m1, y + ncol + c + 8);
        __m512d sih0 = _mm512_maskz_loadu_pd(m0, y + 2 * ncol + c), sih1 = _mm512_maskz_loadu_pd(m1, y + 2 * ncol + c + 8);
        __m512d sil0 = _mm512_maskz_loadu_pd(m0, y + 3 * ncol + c), sil1 = _mm512_maskz_loadu_pd(m1, y + 3 * ncol + c + 8);
        for (long k = 0; k < nk; ++k) {
            const __m512d arh = _mm512_set1_pd(l[k].re.h), arl = _mm512_set1_pd(l[k].re.l), aih = _mm512_set1_pd(l[k].im.h), ail = _mm512_set1_pd(l[k].im.l);
            const double *r = x[k] + c;
            TERM(srh0, srl0, sih0, sil0, _mm512_maskz_loadu_pd(m0, r), _mm512_maskz_loadu_pd(m0, r + ncol), _mm512_maskz_loadu_pd(m0, r + 2 * ncol),
                 _mm512_maskz_loadu_pd(m0, r + 3 * ncol))
            TERM(srh1, srl1, sih1, sil1, _mm512_maskz_loadu_pd(m1, r + 8), _mm512_maskz_loadu_pd(m1, r + ncol + 8), _mm512_maskz_loadu_pd(m1, r + 2 * ncol + 8),
                 _mm512_maskz_loadu_pd(m1, r + 3 * ncol + 8))
        }
        round_store(y + c, y + ncol + c, m0, srh0, srl0); round_store(y + c + 8, y + ncol + c + 8, m1, srh1, srl1);
        round_store(y + 2 * ncol + c, y + 3 * ncol + c, m0, sih0, sil0); round_store(y + 2 * ncol + c + 8, y + 3 * ncol + c + 8, m1, sih1, sil1);
    }
}

// update() of many rows by the same nk rows x, with x packed 16 columns at a time so that the inner loop stays in the first-level cache; L: nk multipliers a row
void update_rows(double *const *y, long nrows, double *const *x, const cx *L, long nk, long ncol, long lo, long hi) {
    std::vector<double> store(64 * nk + 8);
    double *P = store.data();
    while (reinterpret_cast<std::uintptr_t>(P) & 63) ++P;
    for (long c = lo; c < hi; c += 16) {
        const long w = std::min(16L, hi - c);
        const __mmask8 m0 = w >= 8 ? 0xff : (1u << w) - 1, m1 = w >= 16 ? 0xff : w > 8 ? (1u << (w - 8)) - 1 : 0;
        for (long k = 0; k < nk; ++k)
            for (long part = 0; part < 4; ++part) {
                _mm512_store_pd(P + 64 * k + 16 * part, _mm512_maskz_loadu_pd(m0, x[k] + part * ncol + c));
                _mm512_store_pd(P + 64 * k + 16 * part + 8, _mm512_maskz_loadu_pd(m1, x[k] + part * ncol + c + 8));
            }
        for (long i = 0; i < nrows; ++i) {
            double *r = y[i] + c;
            __m512d srh0 = _mm512_maskz_loadu_pd(m0, r), srh1 = _mm512_maskz_loadu_pd(m1, r + 8);
            __m512d srl0 = _mm512_maskz_loadu_pd(m0, r + ncol), srl1 = _mm512_maskz_loadu_pd(m1, r + ncol + 8);
            __m512d sih0 = _mm512_maskz_loadu_pd(m0, r + 2 * ncol), sih1 = _mm512_maskz_loadu_pd(m1, r + 2 * ncol + 8);
            __m512d sil0 = _mm512_maskz_loadu_pd(m0, r + 3 * ncol), sil1 = _mm512_maskz_loadu_pd(m1, r + 3 * ncol + 8);
            const cx *l = L + i * nk;
            for (long k = 0; k < nk; ++k) {
                const __m512d arh = _mm512_set1_pd(l[k].re.h), arl = _mm512_set1_pd(l[k].re.l), aih = _mm512_set1_pd(l[k].im.h), ail = _mm512_set1_pd(l[k].im.l);
                const double *q = P + 64 * k;
                TERM(srh0, srl0, sih0, sil0, _mm512_load_pd(q), _mm512_load_pd(q + 16), _mm512_load_pd(q + 32), _mm512_load_pd(q + 48))
                TERM(srh1, srl1, sih1, sil1, _mm512_load_pd(q + 8), _mm512_load_pd(q + 24), _mm512_load_pd(q + 40), _mm512_load_pd(q + 56))
            }
            round_store(r, r + ncol, m0, srh0, srl0); round_store(r + 8, r + ncol + 8, m1, srh1, srl1);
            round_store(r + 2 * ncol, r + 3 * ncol, m0, sih0, sil0); round_store(r + 2 * ncol + 8, r + 3 * ncol + 8, m1, sih1, sil1);
        }
    }
}
#else
void update(double *y, double *const *x, const cx *l, long nk, long ncol, long lo, long hi) {
    for (long j = lo; j < hi; ++j) {
        double sh = y[j], sl = y[ncol + j], th = y[2 * ncol + j], tl = y[3 * ncol + j];
        for (long k = 0; k < nk; ++k) {
            const cx t = cmul(l[k], get(x[k], ncol, j));
            dd u = two_sum(sh, -t.re.h); sh = u.h; sl += u.l - t.re.l;
            u = two_sum(th, -t.im.h); th = u.h; tl += u.l - t.im.l;
        }
        const dd re = two_sum(sh, sl), im = two_sum(th, tl);
        put(y, ncol, j, {re, im});
    }
}

void update_rows(double *const *y, long nrows, double *const *x, const cx *L, long nk, long ncol, long lo, long hi) {
    for (long i = 0; i < nrows; ++i) update(y[i], x, L + i * nk, nk, ncol, lo, hi);
}
#endif

struct Step {
    std::vector<int> ids;           // the rows of T at this step, in pivoted order
    std::vector<cx> L;              // ids.size() x nb multipliers
    std::vector<double> U;          // nb rows, each 4 arrays of ncol - c0
};

struct LU {
    long N, n, nb, J1, m, ncol;
    bool keep;
    std::vector<Step> steps;
    double logabs = 0, arg = 0;
    cx last{};                      // the border's pivot
    int last_id = -1;
};

struct Matrix {
    const double *const *A, *const *C, *const *Q, *const *d2;   // A, C, Q transposed: column i of L's block at i * N
    const double *scale;                                        // 2 (2 J1 + 1) doubles: (hi, lo) of r^d for d = -J1..J1
    const double *z;                                            // re_hi, re_lo, im_hi, im_lo
    const double *bcol, *brow;                                  // border: complex128, T's last column and last row
};

inline cx entry(const double *const *B, long at, dd s) {
    return {mul({B[0][at], B[1][at]}, s), mul({B[2][at], B[3][at]}, s)};
}

void form_row(const Matrix &M, const LU &f, long g, double *row) {
    const long ncol = f.ncol, n = f.n, nb = f.nb, N = f.N;
    std::memset(row, 0, 4 * ncol * 8);
    if (g == f.m) {                                             // the border row
        for (long v = 0; v < f.m; ++v) put(row, ncol, v, {{M.brow[2 * v], 0}, {M.brow[2 * v + 1], 0}});
        return;
    }
    const long b = g / nb, q = g % nb, a = q % n, i = b * n + a;
    const bool is_k = q >= n;
    for (long bp = std::max(b - 1, 0L); bp < f.J1; ++bp) {
        const long d = b - bp + f.J1;
        const dd s{M.scale[2 * d], M.scale[2 * d + 1]};
        for (long ap = 0; ap < n; ++ap) {
            const long at = i * N + bp * n + ap;
            if (!is_k) {
                put(row, ncol, bp * nb + ap, entry(M.A, at, s));
                put(row, ncol, bp * nb + n + ap, entry(M.Q, at, s));
            } else {
                put(row, ncol, bp * nb + ap, entry(M.C, at, s));
            }
        }
    }
    if (is_k) put(row, ncol, g, {{-M.d2[0][i], -M.d2[1][i]}, {-M.d2[2][i], -M.d2[3][i]}});
    cx zz{{M.z[0], M.z[1]}, {M.z[2], M.z[3]}};
    put(row, ncol, g, csub(get(row, ncol, g), zz));
    if (ncol > f.m) put(row, ncol, f.m, {{M.bcol[2 * g], 0}, {M.bcol[2 * g + 1], 0}});
}

int parity(const std::vector<int> &p) {
    std::vector<char> seen(p.size(), 0);
    int odd = 0;
    for (size_t i = 0; i < p.size(); ++i) {
        size_t len = 0;
        for (size_t j = i; !seen[j]; j = p[j]) { seen[j] = 1; ++len; }
        if (len) odd ^= (len - 1) & 1;
    }
    return odd;
}

}  // namespace

extern "C" {

#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif

// mutate: 0 none, 1 leave out the Schur update of one step, 2 take no pivots
API void *hlu_factor(long N, long n, const double *const *A, const double *const *C, const double *const *Q, const double *const *d2, const double *scale,
                     const double *z, const double *bcol, const double *brow, int keep, int mutate) {
    LU *f = new LU;
    f->N = N; f->n = n; f->nb = 2 * n; f->J1 = N / n; f->m = 2 * N; f->ncol = f->m + (bcol ? 1 : 0); f->keep = keep != 0;
    const long nb = f->nb, ncol = f->ncol, J1 = f->J1;
    Matrix M{A, C, Q, d2, scale, z, bcol, brow};
    const long nrows = 2 * nb + 1;
    std::vector<double> store(4 * ncol * nrows);
    std::vector<double *> idle;
    for (long r = 0; r < nrows; ++r) idle.push_back(store.data() + 4 * ncol * r);
    std::vector<double *> act; std::vector<int> ids;
    auto take = [&](long g) { double *row = idle.back(); idle.pop_back(); form_row(M, *f, g, row); act.push_back(row); ids.push_back((int)g); };
    for (long g = 0; g < nb; ++g) take(g);
    if (bcol) take(f->m);
    std::vector<int> order(ncol, -1);
    std::vector<cx> l(nb), rest;
    for (long b = 0; b < J1; ++b) {
        const long c0 = b * nb, c1 = c0 + nb;
        if (b + 1 < J1) for (long g = c1; g < c1 + nb; ++g) take(g);
        const long nact = (long)act.size();
        for (long j = 0; j < nb; ++j) {
            const long col = c0 + j;
            long p = j;
            if (mutate != 2) {
                double best = -1;
                for (long i = j; i < nact; ++i) {
                    double v = std::fabs(act[i][col]) + std::fabs(act[i][2 * ncol + col]);
                    if (v > best) { best = v; p = i; }
                }
            }
            std::swap(act[j], act[p]); std::swap(ids[j], ids[p]);
            const cx rec = reciprocal(get(act[j], ncol, col));
            for (long i = j + 1; i < nact; ++i) {
                const cx mult = cmul(get(act[i], ncol, col), rec);
                put(act[i], ncol, col, mult);
                update(act[i], &act[j], &mult, 1, ncol, col + 1, c1);
            }
        }
        for (long i = 1; i < std::min(nact, nb); ++i) {                 // the pivot rows among themselves, then all the others by them
            for (long k = 0; k < i; ++k) l[k] = get(act[i], ncol, c0 + k);
            update(act[i], act.data(), l.data(), i, ncol, c1, ncol);
        }
        if (nact > nb && !(mutate == 1 && b == J1 / 2)) {
            rest.resize((nact - nb) * nb);
            for (long i = nb; i < nact; ++i)
                for (long k = 0; k < nb; ++k) rest[(i - nb) * nb + k] = get(act[i], ncol, c0 + k);
            update_rows(act.data() + nb, nact - nb, act.data(), rest.data(), nb, ncol, c1, ncol);
        }
        for (long j = 0; j < nb; ++j) {
            const double re = act[j][c0 + j], im = act[j][2 * ncol + c0 + j];
            f->logabs += std::log(std::hypot(re, im)); f->arg += std::atan2(im, re);
            order[c0 + j] = ids[j];
        }
        if (f->keep) {
            f->steps.emplace_back();
            Step &s = f->steps.back();
            s.ids = ids;
            s.L.assign(nact * nb, cx{});
            for (long i = 0; i < nact; ++i)
                for (long k = 0; k < std::min(i, nb); ++k) s.L[i * nb + k] = get(act[i], ncol, c0 + k);
            const long w = ncol - c0;
            s.U.resize(4 * w * nb);
            for (long j = 0; j < nb; ++j)
                for (long part = 0; part < 4; ++part) std::memcpy(s.U.data() + (4 * j + part) * w, act[j] + part * ncol + c0, w * 8);
        }
        for (long j = 0; j < nb; ++j) idle.push_back(act[j]);
        act.erase(act.begin(), act.begin() + nb); ids.erase(ids.begin(), ids.begin() + nb);
    }
    if (bcol) {
        f->last = get(act[0], ncol, f->m); f->last_id = ids[0]; order[f->m] = ids[0];
        f->logabs += std::log(std::hypot(f->last.re.h, f->last.im.h)); f->arg += std::atan2(f->last.im.h, f->last.re.h);
    }
    if (parity(order)) f->arg += 3.14159265358979323846;
    return f;
}

API void hlu_logdet(const void *p, double *out) { const LU *f = (const LU *)p; out[0] = f->logabs; out[1] = f->arg; }

API void hlu_free(void *p) { delete (LU *)p; }

// T x = b (trans 0) or T^T x = b (trans 1); b and x complex128 of length ncol
API int hlu_solve(const void *p, int trans, const double *b, double *x) {
    const LU &f = *(const LU *)p;
    if (!f.keep) return 1;
    const long nb = f.nb, ncol = f.ncol, m = f.m;
    std::vector<cx> y(ncol), out(ncol), res(ncol);
    for (long i = 0; i < ncol; ++i) y[i] = {{b[2 * i], 0}, {b[2 * i + 1], 0}};
    auto U = [&](const Step &s, long c0, long j, long col) {
        const long w = ncol - c0, at = col - c0;
        return cx{{s.U[(4 * j) * w + at], s.U[(4 * j + 1) * w + at]}, {s.U[(4 * j + 2) * w + at], s.U[(4 * j + 3) * w + at]}};
    };
    std::vector<cx> v(2 * nb + 1);
    if (!trans) {
        for (size_t t = 0; t < f.steps.size(); ++t) {
            const Step &s = f.steps[t]; const long c0 = (long)t * nb, nact = (long)s.ids.size();
            for (long i = 0; i < nact; ++i) v[i] = y[s.ids[i]];
            for (long i = 1; i < nact; ++i)
                for (long k = 0; k < std::min(i, nb); ++k) v[i] = csub(v[i], cmul(s.L[i * nb + k], v[k]));
            for (long j = 0; j < nb; ++j) out[c0 + j] = v[j];
            for (long i = nb; i < nact; ++i) y[s.ids[i]] = v[i];
        }
        if (ncol > m) res[m] = cmul(y[f.last_id], reciprocal(f.last));
        for (long t = (long)f.steps.size() - 1; t >= 0; --t) {
            const Step &s = f.steps[t]; const long c0 = t * nb;
            for (long j = nb - 1; j >= 0; --j) {
                cx a = out[c0 + j];
                for (long col = c0 + j + 1; col < ncol; ++col) a = csub(a, cmul(U(s, c0, j, col), res[col]));
                res[c0 + j] = cmul(a, reciprocal(U(s, c0, j, c0 + j)));
            }
        }
    } else {
        for (size_t t = 0; t < f.steps.size(); ++t) {
            const Step &s = f.steps[t]; const long c0 = (long)t * nb;
            for (long j = 0; j < nb; ++j) {
                out[c0 + j] = cmul(y[c0 + j], reciprocal(U(s, c0, j, c0 + j)));
                for (long col = c0 + j + 1; col < ncol; ++col) y[col] = csub(y[col], cmul(U(s, c0, j, col), out[c0 + j]));
            }
        }
        if (ncol > m) res[f.last_id] = cmul(y[m], reciprocal(f.last));
        for (long t = (long)f.steps.size() - 1; t >= 0; --t) {
            const Step &s = f.steps[t]; const long c0 = t * nb, nact = (long)s.ids.size();
            for (long j = 0; j < nb; ++j) v[j] = out[c0 + j];
            for (long i = nb; i < nact; ++i) v[i] = res[s.ids[i]];
            for (long k = nb - 1; k >= 0; --k)
                for (long i = k + 1; i < nact; ++i) v[k] = csub(v[k], cmul(s.L[i * nb + k], v[i]));
            for (long i = 0; i < nact; ++i) res[s.ids[i]] = v[i];
        }
    }
    for (long i = 0; i < ncol; ++i) { x[2 * i] = res[i].re.h; x[2 * i + 1] = res[i].im.h; }
    return 0;
}

}  // extern "C"
