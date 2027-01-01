// Discretely self-similar solutions of the spherical Einstein-scalar equations at D = 4, in polar slices from the center
// to the light cone. The equations and their symbolic check are in eqs_check.py, the operator matrices come from ops.py.
//
// Fields U, v on the Chebyshev-Lobatto points of y = z^2, state (U, v), state(tau + h) = -state(tau).
// Time: Radau IIA collocation. Period: multiple shooting over S pieces of the half period h, Newton for all pieces and h
// at once (double-double states and residuals, double Jacobian).
// Radau IIA: Hairer and Wanner, Solving Ordinary Differential Equations II, chapter IV. Double-double: Dekker,
// Numer. Math. 18 (1971) 224; Hida, Li and Bailey, ARITH-15 (2001) 155.
//
//   polar OPS START OUT [--steps n] [--refine k:f,...] [--threads 5] [--move s] [--scale s] [--maxit 30] [--tol 1e-22] [--rtol 1e-12] [--mutate ucoef|vcoef|adjoint]
//       [--damp natural|residual|full] [--weight none|field] [--mu x]
//
// --move s starts from the period times (1 + s), --scale s from the fields times (1 + s). --mutate changes one coefficient of the equations by 1e-4.
// Build: c++ -O3 -std=c++20 -ffp-contract=off polar.cpp -framework Accelerate -o polar   (macOS)
#define ACCELERATE_NEW_LAPACK
#include <Accelerate/Accelerate.h>
#ifdef __aarch64__
#include <arm_neon.h>
#endif

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <string>
#include <thread>
#include <vector>

using std::vector;
using cplx = std::complex<double>;

// ---------------------------------------------------------------- double-double
struct dd {
    double hi = 0, lo = 0;
};
static inline dd quick(double a, double b) {
    double s = a + b;
    return {s, b - (s - a)};
}
static inline void two_sum(double a, double b, double &s, double &e) {
    s = a + b;
    double bb = s - a;
    e = (a - (s - bb)) + (b - bb);
}
static inline dd operator+(dd a, dd b) {
    double s, e, t, f;
    two_sum(a.hi, b.hi, s, e);
    two_sum(a.lo, b.lo, t, f);
    dd r = quick(s, e + t);
    return quick(r.hi, r.lo + f);
}
static inline dd operator-(dd a) { return {-a.hi, -a.lo}; }
static inline dd operator-(dd a, dd b) { return a + (-b); }
static inline dd operator*(dd a, dd b) {
    double p = a.hi * b.hi;
    double e = std::fma(a.hi, b.hi, -p) + a.hi * b.lo + a.lo * b.hi;
    return quick(p, e);
}
static inline dd operator/(dd a, dd b) {
    double q1 = a.hi / b.hi;
    dd r = a - b * dd{q1, 0};
    double q2 = r.hi / b.hi;
    r = r - b * dd{q2, 0};
    double q3 = r.hi / b.hi;
    return quick(q1, q2) + dd{q3, 0};
}
static dd dd_exp(dd x) {
    const dd ln2{0.6931471805599453, 2.3190468138462996e-17};
    double k = std::nearbyint(x.hi / ln2.hi);
    dd r = x - ln2 * dd{k, 0};
    r = {r.hi / 256, r.lo / 256};
    dd s{0, 0}, t = r;  // expm1(r)
    for (int n = 1; n <= 11; n++) {
        s = s + t;
        t = t * r / dd{double(n + 1), 0};
    }
    for (int i = 0; i < 8; i++) s = dd{2 * s.hi, 2 * s.lo} + s * s;
    s = s + dd{1, 0};
    return {std::ldexp(s.hi, int(k)), std::ldexp(s.lo, int(k))};
}

// y = M x for a row-major dd matrix. Eight running sums (NEON on arm64), added at the end.
static void matvec(const vector<dd> &M, const dd *x, dd *y, int n) {
    for (int i = 0; i < n; i++) {
        const dd *row = &M[size_t(i) * n];
        double s = 0, c = 0;
        int j = 0;
#ifdef __aarch64__
        float64x2_t vs[4], vc[4];
        for (int k = 0; k < 4; k++) vs[k] = vc[k] = vdupq_n_f64(0);
        for (; j + 8 <= n; j += 8)
            for (int k = 0; k < 4; k++) {
                float64x2x2_t a = vld2q_f64(&row[j + 2 * k].hi), b = vld2q_f64(&x[j + 2 * k].hi);
                float64x2_t p = vmulq_f64(a.val[0], b.val[0]);
                float64x2_t pe = vfmaq_f64(vnegq_f64(p), a.val[0], b.val[0]);
                pe = vaddq_f64(pe, vmulq_f64(a.val[0], b.val[1]));
                pe = vaddq_f64(pe, vmulq_f64(a.val[1], b.val[0]));
                float64x2_t t = vaddq_f64(vs[k], p), bb = vsubq_f64(t, vs[k]);
                float64x2_t e = vaddq_f64(vsubq_f64(vs[k], vsubq_f64(t, bb)), vsubq_f64(p, bb));
                vs[k] = t;
                vc[k] = vaddq_f64(vc[k], vaddq_f64(e, pe));
            }
        for (int k = 0; k < 8; k++) {
            double t, e;
            two_sum(s, vs[k / 2][k % 2], t, e);
            s = t;
            c += e + vc[k / 2][k % 2];
        }
#endif
        for (; j < n; j++) {
            double p = row[j].hi * x[j].hi;
            double pe = std::fma(row[j].hi, x[j].hi, -p) + row[j].hi * x[j].lo + row[j].lo * x[j].hi;
            double t, e;
            two_sum(s, p, t, e);
            s = t;
            c += e + pe;
        }
        y[i] = quick(s, c);
    }
}

// ---------------------------------------------------------------- operators
struct Ops {
    int N = 0, s = 0;
    double B = 0;  // the map of ops.py: q = (1 + B) y / (B + y) if B > 0, log(1 + y/|B|) / log(1 + 1/|B|) if B < 0, y if 0
    vector<dd> y, D, I, K, e1, A;
    vector<double> dD, dI, dK, de1, dy;
    vector<cplx> lam, T, Ti;
    double cu = 1, cv = 1;  // coefficients that --mutate changes
};

static double read_num(FILE *f) {
    double x;
    if (fscanf(f, "%lf", &x) != 1) {
        fprintf(stderr, "short file\n");
        exit(3);
    }
    return x;
}
static dd read_dd(FILE *f) {
    double h = read_num(f), l = read_num(f);
    return {h, l};
}
static Ops load_ops(const char *path) {
    FILE *f = fopen(path, "r");
    char tag[8];
    int ver;
    Ops o;
    if (!f || fscanf(f, "%7s %d %d %d %lf", tag, &ver, &o.N, &o.s, &o.B) != 5 || strcmp(tag, "ops") || ver != 2) {
        fprintf(stderr, "bad ops file %s\n", path);
        exit(3);
    }
    int N = o.N, s = o.s;
    auto get = [&](vector<dd> &v, int n) {
        v.resize(n);
        for (auto &x : v) x = read_dd(f);
    };
    get(o.y, N);
    get(o.D, N * N);
    get(o.I, N * N);
    get(o.K, N * N);
    get(o.e1, N);
    get(o.A, s * s);
    auto getc = [&](vector<cplx> &v, int n) {
        v.resize(n);
        for (auto &x : v) {
            double re = read_num(f), im = read_num(f);
            x = {re, im};
        }
    };
    getc(o.lam, s);
    getc(o.T, s * s);
    getc(o.Ti, s * s);
    fclose(f);
    auto hi = [](const vector<dd> &v) {
        vector<double> r(v.size());
        for (size_t i = 0; i < v.size(); i++) r[i] = v[i].hi;
        return r;
    };
    o.dD = hi(o.D);
    o.dI = hi(o.I);
    o.dK = hi(o.K);
    o.de1 = hi(o.e1);
    o.dy = hi(o.y);
    return o;
}

// ---------------------------------------------------------------- right-hand side
struct Metric {
    vector<dd> q, sig, e, P, b;
    dd P1;
};

static void metric(const Ops &o, const dd *w, Metric &m) {
    int N = o.N;
    const dd *U = w, *v = w + N;
    m.q.resize(N);
    m.sig.resize(N);
    m.e.resize(N);
    m.P.resize(N);
    m.b.resize(N);
    for (int j = 0; j < N; j++) {
        dd q = U[j] * U[j] + o.y[j] * (v[j] * v[j]);
        m.q[j] = {q.hi / 2, q.lo / 2};
    }
    matvec(o.I, m.q.data(), m.sig.data(), N);
    for (int j = 0; j < N; j++) m.e[j] = dd_exp(m.sig[j]);
    matvec(o.K, m.e.data(), m.P.data(), N);
    dd P1{0, 0};
    for (int j = 0; j < N; j++) P1 = P1 + o.e1[j] * m.P[j];
    m.P1 = P1;
    for (int j = 0; j < N; j++) m.b[j] = m.P[j] / P1;
}

static void rhs(const Ops &o, const dd *w, dd *f) {
    int N = o.N;
    const dd *U = w, *v = w + N;
    Metric m;
    metric(o, w, m);
    vector<dd> bv(N), bU(N), Dbv(N), DbU(N), DU(N), Dv(N);
    for (int j = 0; j < N; j++) {
        bv[j] = m.b[j] * v[j];
        bU[j] = m.b[j] * U[j];
    }
    matvec(o.D, bv.data(), Dbv.data(), N);
    matvec(o.D, bU.data(), DbU.data(), N);
    matvec(o.D, U, DU.data(), N);
    matvec(o.D, v, Dv.data(), N);
    const dd two{2, 0}, three{3, 0}, cu{o.cu, 0}, cv{o.cv, 0};
    for (int j = 0; j < N; j++) {
        f[j] = three * bv[j] + two * (o.y[j] * (Dbv[j] - DU[j])) - cu * U[j];
        f[N + j] = two * (DbU[j] - cv * v[j] - o.y[j] * Dv[j]);
    }
}

static void gemm(int m, int n, int k, const double *A, const double *B, double *C) {  // column-major C = A B
    cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, m, n, k, 1.0, A, m, B, k, 0.0, C, m);
}

// J[i + j*2N] = d f_i / d w_j
static void jacobian(const Ops &o, const dd *w, double *J) {
    int N = o.N, n = 2 * N;
    Metric m;
    metric(o, w, m);
    // delta b = (K - b e1^T K) diag(e) I delta q / P1
    vector<double> L(size_t(N) * N), R(size_t(N) * N), Mb(size_t(N) * N), e1K(N, 0.0);
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++) e1K[j] += o.de1[i] * o.dK[size_t(i) * N + j];
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++) {
            L[i + size_t(j) * N] = (o.dK[size_t(i) * N + j] - m.b[i].hi * e1K[j]) * m.e[j].hi / m.P1.hi;
            R[i + size_t(j) * N] = o.dI[size_t(i) * N + j];
        }
    gemm(N, N, N, L.data(), R.data(), Mb.data());
    vector<double> Abv(size_t(N) * n), AbU(size_t(N) * n), Dl(size_t(N) * N), Dm(size_t(N) * N), top(size_t(N) * n),
        bot(size_t(N) * n);
    for (int j = 0; j < N; j++) {
        double dqU = w[j].hi, dqv = o.dy[j] * w[N + j].hi;
        for (int i = 0; i < N; i++) {
            double Bu = Mb[i + size_t(j) * N] * dqU, Bv = Mb[i + size_t(j) * N] * dqv;
            Abv[i + size_t(j) * N] = w[N + i].hi * Bu;
            Abv[i + size_t(j + N) * N] = w[N + i].hi * Bv;
            AbU[i + size_t(j) * N] = w[i].hi * Bu;
            AbU[i + size_t(j + N) * N] = w[i].hi * Bv;
        }
        Abv[j + size_t(j + N) * N] += m.b[j].hi;
        AbU[j + size_t(j) * N] += m.b[j].hi;
    }
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++) {
            Dl[i + size_t(j) * N] = 2 * o.dy[i] * o.dD[size_t(i) * N + j] + (i == j ? 3.0 : 0.0);
            Dm[i + size_t(j) * N] = 2 * o.dD[size_t(i) * N + j];
        }
    gemm(N, n, N, Dl.data(), Abv.data(), top.data());
    gemm(N, n, N, Dm.data(), AbU.data(), bot.data());
    for (int j = 0; j < n; j++)
        for (int i = 0; i < N; i++) {
            J[i + size_t(j) * n] = top[i + size_t(j) * N];
            J[N + i + size_t(j) * n] = bot[i + size_t(j) * N];
        }
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            double yD = 2 * o.dy[i] * o.dD[size_t(i) * N + j];
            J[i + size_t(j) * n] -= yD;
            J[N + i + size_t(N + j) * n] -= yD;
        }
        J[i + size_t(i) * n] -= o.cu;
        J[N + i + size_t(N + i) * n] -= 2 * o.cv;
    }
}

// ---------------------------------------------------------------- one piece
struct Flow {
    vector<dd> end;
    vector<double> M;  // column-major d end / d start, then one column d end / d h
    bool ok = true;
};

static Flow integrate(const Ops &o, const vector<dd> &w0, dd dt, int steps, double dt_dh, bool tangent) {
    const int s = o.s, n = 2 * o.N;
    Flow out;
    vector<dd> y = w0, Z(size_t(s) * n), F(size_t(s) * n), yy(n), R(size_t(s) * n);
    vector<double> V;
    if (tangent) {
        V.assign(size_t(n) * (n + 1), 0.0);
        for (int i = 0; i < n; i++) V[i + size_t(i) * n] = 1;
    }
    // stage abscissae and the predictor from the previous step
    vector<double> c(s, 0.0);
    for (int i = 0; i < s; i++)
        for (int j = 0; j < s; j++) c[i] += o.A[i * s + j].hi;
    vector<double> pred(size_t(s) * s);
    for (int j = 0; j < s; j++) {
        double t = 1 + c[j];
        for (int i = 0; i < s; i++) {
            double l = t / c[i];
            for (int k = 0; k < s; k++)
                if (k != i) l *= (t - c[k]) / (c[i] - c[k]);
            pred[j * s + i] = l;
        }
    }
    vector<int> uniq, pair(s, -1);
    for (int i = 0; i < s; i++)
        if (o.lam[i].imag() >= 0) uniq.push_back(i);
    vector<vector<cplx>> lu(s);
    vector<vector<__LAPACK_int>> piv(s);
    vector<double> J(size_t(n) * n);
    bool have_prev = false;
    __LAPACK_int ln = n, info = 0, one = 1;
    auto factor = [&]() {
        jacobian(o, y.data(), J.data());
        for (int i : uniq) {
            lu[i].assign(size_t(n) * n, 0.0);
            for (size_t k = 0; k < J.size(); k++) lu[i][k] = -J[k];
            for (int d = 0; d < n; d++) lu[i][d + size_t(d) * n] += o.lam[i] / dt.hi;
            piv[i].resize(n);
            zgetrf_(&ln, &ln, reinterpret_cast<__LAPACK_double_complex *>(lu[i].data()), &ln, piv[i].data(), &info);
        }
    };
    for (int step = 0; step < steps; step++) {
        double scale = 0;
        for (auto &x : y) scale = std::max(scale, std::fabs(x.hi));
        if (have_prev) {
            vector<double> P(size_t(s) * n);
            for (int j = 0; j < s; j++)
                for (int k = 0; k < n; k++) {
                    double v = -Z[size_t(s - 1) * n + k].hi;
                    for (int i = 0; i < s; i++) v += pred[j * s + i] * Z[size_t(i) * n + k].hi;
                    P[size_t(j) * n + k] = v;
                }
            for (size_t k = 0; k < P.size(); k++) Z[k] = {P[k], 0};
        } else {
            std::fill(Z.begin(), Z.end(), dd{});
        }
        factor();  // a fresh Jacobian each step costs less than the extra iterations with an old one
        double prev = 1e300;
        bool done = false;
        for (int it = 0; it < 80 && !done; it++) {
            for (int i = 0; i < s; i++) {
                for (int k = 0; k < n; k++) yy[k] = y[k] + Z[size_t(i) * n + k];
                rhs(o, yy.data(), &F[size_t(i) * n]);
            }
            for (int i = 0; i < s; i++)
                for (int k = 0; k < n; k++) {
                    dd acc{};
                    for (int j = 0; j < s; j++) acc = acc + o.A[i * s + j] * F[size_t(j) * n + k];
                    R[size_t(i) * n + k] = dt * acc - Z[size_t(i) * n + k];
                }
            vector<vector<cplx>> W(s);
            for (int i : uniq) {
                W[i].assign(n, 0.0);
                for (int j = 0; j < s; j++)
                    for (int k = 0; k < n; k++) W[i][k] += o.Ti[i * s + j] * R[size_t(j) * n + k].hi;
                for (int k = 0; k < n; k++) W[i][k] *= o.lam[i] / dt.hi;
                char tr = 'N';
                zgetrs_(&tr, &ln, &one, reinterpret_cast<__LAPACK_double_complex *>(lu[i].data()), &ln, piv[i].data(),
                        reinterpret_cast<__LAPACK_double_complex *>(W[i].data()), &ln, &info);
            }
            double delta = 0;
            for (int i = 0; i < s; i++)
                for (int k = 0; k < n; k++) {
                    double d = 0;
                    for (int j : uniq) d += (o.lam[j].imag() > 0 ? 2.0 : 1.0) * (o.T[i * s + j] * W[j][k]).real();
                    Z[size_t(i) * n + k] = Z[size_t(i) * n + k] + dd{d, 0};
                    delta = std::max(delta, std::fabs(d));
                }
            if (!std::isfinite(delta) || delta > 1e6) break;
            if (delta < 1e-25 * (1 + scale) || (delta < 1e-21 * (1 + scale) && delta > 0.5 * prev)) done = true;
            prev = delta;
        }
        if (!done) {
            out.ok = false;
            return out;
        }
        if (tangent) {
            __LAPACK_int m = s * n;
            vector<double> S(size_t(m) * m, 0.0), B(size_t(m) * (n + 1), 0.0), Jj(size_t(n) * n), JV(size_t(n) * (n + 1));
            for (int j = 0; j < s; j++) {
                for (int k = 0; k < n; k++) yy[k] = y[k] + Z[size_t(j) * n + k];
                jacobian(o, yy.data(), Jj.data());
                gemm(n, n + 1, n, Jj.data(), V.data(), JV.data());
                for (int i = 0; i < s; i++) {
                    double a = dt.hi * o.A[i * s + j].hi;
                    for (int q = 0; q < n; q++)
                        for (int p = 0; p < n; p++) {
                            S[(i * n + p) + size_t(j * n + q) * m] -= a * Jj[p + size_t(q) * n];
                            B[(i * n + p) + size_t(q) * m] += a * JV[p + size_t(q) * n];
                        }
                    for (int p = 0; p < n; p++)  // d/dh, with the stage's dt
                        B[(i * n + p) + size_t(n) * m] +=
                            a * JV[p + size_t(n) * n] + o.A[i * s + j].hi * dt_dh * F[size_t(j) * n + p].hi;
                }
            }
            for (int d = 0; d < m; d++) S[d + size_t(d) * m] += 1;
            vector<__LAPACK_int> p(m);
            __LAPACK_int mm = m, nc = n + 1;
            dgetrf_(&mm, &mm, S.data(), &mm, p.data(), &info);
            // only the last stage is used, so the back substitution stops after its diagonal block
            dlaswp_(&nc, B.data(), &mm, &one, &mm, p.data(), &one);
            cblas_dtrsm(CblasColMajor, CblasLeft, CblasLower, CblasNoTrans, CblasUnit, m, n + 1, 1.0, S.data(), m, B.data(), m);
            size_t last = size_t(s - 1) * n;
            cblas_dtrsm(CblasColMajor, CblasLeft, CblasUpper, CblasNoTrans, CblasNonUnit, n, n + 1, 1.0,
                        S.data() + last + last * m, m, B.data() + last, m);
            for (int q = 0; q <= n; q++)
                for (int k = 0; k < n; k++) V[k + size_t(q) * n] += B[last + k + size_t(q) * m];
        }
        for (int k = 0; k < n; k++) y[k] = y[k] + Z[size_t(s - 1) * n + k];
        have_prev = true;
    }
    out.end = y;
    out.M = std::move(V);
    return out;
}

// ---------------------------------------------------------------- states
struct State {
    int M = 0, S = 0;
    double B = 0;
    dd h;
    vector<vector<dd>> w;  // S pieces of 2 (M + 1)
};

static State load_state(const char *path) {
    FILE *f = fopen(path, "r");
    char tag[8];
    int ver;
    State st;
    if (!f || fscanf(f, "%7s %d %d %d %lf", tag, &ver, &st.M, &st.S, &st.B) != 5 || strcmp(tag, "polar") || ver != 2) {
        fprintf(stderr, "bad state file %s\n", path);
        exit(3);
    }
    st.h = read_dd(f);
    st.w.assign(st.S, vector<dd>(2 * (st.M + 1)));
    for (auto &p : st.w)
        for (auto &x : p) x = read_dd(f);
    fclose(f);
    return st;
}
static void save_state(const std::string &path, const State &st) {
    std::string tmp = path + ".tmp";
    FILE *f = fopen(tmp.c_str(), "w");
    fprintf(f, "polar 2\n%d %d %.17g\n%.17g %.17g\n", st.M, st.S, st.B, st.h.hi, st.h.lo);
    for (auto &p : st.w)
        for (auto &x : p) fprintf(f, "%.17g %.17g\n", x.hi, x.lo);
    fclose(f);
    rename(tmp.c_str(), path.c_str());
}

// carry a state to another M or map by barycentric interpolation (a starting guess, so double)
static void regrid(State &st, const Ops &o) {
    int M0 = st.M, M1 = o.N - 1;
    if (M0 == M1 && st.B == o.B) return;
    vector<double> q0(M0 + 1), wt(M0 + 1);
    for (int j = 0; j <= M0; j++) {
        double t = std::sin(M_PI * j / (2.0 * M0));
        q0[j] = t * t;
        wt[j] = (j % 2 ? -1.0 : 1.0) * ((j == 0 || j == M0) ? 0.5 : 1.0);
    }
    for (auto &p : st.w) {
        vector<dd> r(2 * (M1 + 1));
        for (int i = 0; i <= M1; i++) {
            double y = o.dy[i], q = st.B > 0 ? (1 + st.B) * y / (st.B + y) : st.B < 0 ? std::log1p(-y / st.B) / std::log1p(-1 / st.B) : y, den = 0, a = 0, b = 0;
            int hit = -1;
            for (int j = 0; j <= M0; j++) {
                if (std::fabs(q - q0[j]) < 1e-14) {
                    hit = j;
                    break;
                }
                double c = wt[j] / (q - q0[j]);
                den += c;
                a += c * p[j].hi;
                b += c * p[M0 + 1 + j].hi;
            }
            r[i] = {hit >= 0 ? p[hit].hi : a / den, 0};
            r[M1 + 1 + i] = {hit >= 0 ? p[M0 + 1 + hit].hi : b / den, 0};
        }
        p = r;
    }
    st.M = M1;
    st.B = o.B;
}

static void parallel_for(int n, int threads, const std::function<void(int)> &job) {
    std::atomic<int> next{0};
    vector<std::thread> pool;
    for (int t = 0; t < std::min(threads, n); t++)
        pool.emplace_back([&] {
            for (int k; (k = next++) < n;) job(k);
        });
    for (auto &t : pool) t.join();
}

// ---------------------------------------------------------------- the linear system of one Newton step
//   M_k d_k - d_{k+1} + c_k dh = f_k (k < S - 1),  M_{S-1} d_{S-1} + d_0 + c_{S-1} dh = f_{S-1},  p . d_0 = f_ph
// d_1, ..., d_{S-1} are eliminated in turn by a QR of the two block rows that hold them; no transfer matrices are
// multiplied together, so the growth over the half period does not enter.
struct Cyclic {
    int n = 0, S = 0;
    vector<vector<double>> qr, tau, T, U, u;  // per eliminated block
    vector<double> last, reduced;             // the system left for (d_0, dh), factored and not
    vector<double> w;                         // the elimination solves for w times each state, piece by piece
    vector<__LAPACK_int> piv;
    double mu = 0;                            // Tikhonov damping of the reduced system, relative to its largest singular value
    vector<double> left, sing, right;         // its SVD, used when mu > 0

    static void apply(const vector<double> &qr, const vector<double> &tau, double *C, int m, int n, int cols, char tr = 'T') {
        __LAPACK_int mm = m, nn = n, nc = cols, info = 0, lwork = -1;
        char side = 'L';
        double ask;
        dormqr_(&side, &tr, &mm, &nc, &nn, const_cast<double *>(qr.data()), &mm, tau.data(), C, &mm, &ask, &lwork, &info);
        lwork = __LAPACK_int(ask);
        vector<double> work(lwork);
        dormqr_(&side, &tr, &mm, &nc, &nn, const_cast<double *>(qr.data()), &mm, tau.data(), C, &mm, work.data(), &lwork, &info);
    }

    void factor(const vector<const double *> &M0, const vector<vector<double>> &c0, const vector<double> &phase0) {
        const int m = 2 * n;
        vector<vector<double>> Ms(S, vector<double>(size_t(n) * n)), c(c0);
        vector<const double *> M(S);
        vector<double> phase(phase0);
        for (int k = 0; k < S; k++) {
            const double *in = &w[size_t(k) * n], *out = &w[size_t((k + 1) % S) * n];
            for (int j = 0; j < n; j++)
                for (int i = 0; i < n; i++) Ms[k][i + size_t(j) * n] = out[i] * M0[k][i + size_t(j) * n] / in[j];
            for (int i = 0; i < n; i++) c[k][i] *= out[i];
            M[k] = Ms[k].data();
        }
        for (int j = 0; j < n; j++) phase[j] /= w[j];
        qr.assign(S, {});
        tau.assign(S, {});
        T.assign(S, {});
        U.assign(S, {});
        u.assign(S, {});
        vector<double> Aa(size_t(n) * n, 0.0), G(M[0], M[0] + size_t(n) * n), g = c[0];
        for (int i = 0; i < n; i++) Aa[i + size_t(i) * n] = -1;
        for (int k = 1; k < S; k++) {
            bool end = k == S - 1;
            qr[k].assign(size_t(m) * n, 0.0);
            for (int j = 0; j < n; j++)
                for (int i = 0; i < n; i++) {
                    qr[k][i + size_t(j) * m] = Aa[i + size_t(j) * n];
                    qr[k][n + i + size_t(j) * m] = M[k][i + size_t(j) * n];
                }
            tau[k].resize(n);
            __LAPACK_int mm = m, nn = n, info = 0, lwork = 64 * n;
            vector<double> work(lwork);
            dgeqrf_(&mm, &nn, qr[k].data(), &mm, tau[k].data(), work.data(), &lwork, &info);
            // columns: d_{k+1} (n, absent at the end), d_0 (n), dh (1)
            int nx = end ? 0 : n, cols = nx + n + 1;
            vector<double> C(size_t(m) * cols, 0.0);
            for (int i = 0; i < nx; i++) C[n + i + size_t(i) * m] = -1;
            for (int j = 0; j < n; j++)
                for (int i = 0; i < n; i++) C[i + size_t(nx + j) * m] = G[i + size_t(j) * n];
            if (end)
                for (int i = 0; i < n; i++) C[n + i + size_t(i) * m] += 1;
            for (int i = 0; i < n; i++) {
                C[i + size_t(cols - 1) * m] = g[i];
                C[n + i + size_t(cols - 1) * m] = c[k][i];
            }
            apply(qr[k], tau[k], C.data(), m, n, cols);
            T[k].assign(size_t(n) * nx, 0.0);
            U[k].assign(size_t(n) * n, 0.0);
            u[k].assign(n, 0.0);
            vector<double> G2(size_t(n) * n);
            for (int j = 0; j < nx; j++)
                for (int i = 0; i < n; i++) {
                    T[k][i + size_t(j) * n] = C[i + size_t(j) * m];
                    Aa[i + size_t(j) * n] = C[n + i + size_t(j) * m];
                }
            for (int j = 0; j < n; j++)
                for (int i = 0; i < n; i++) {
                    U[k][i + size_t(j) * n] = C[i + size_t(nx + j) * m];
                    G2[i + size_t(j) * n] = C[n + i + size_t(nx + j) * m];
                }
            for (int i = 0; i < n; i++) {
                u[k][i] = C[i + size_t(cols - 1) * m];
                g[i] = C[n + i + size_t(cols - 1) * m];
            }
            G = G2;
        }
        int N1 = n + 1;
        last.assign(size_t(N1) * N1, 0.0);
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < n; i++) last[i + size_t(j) * N1] = G[i + size_t(j) * n];
            last[n + size_t(j) * N1] = phase[j];
        }
        for (int i = 0; i < n; i++) last[i + size_t(n) * N1] = g[i];
        reduced = last;
        __LAPACK_int nn = N1, info = 0;
        piv.resize(N1);
        if (mu > 0) {
            char all = 'A';
            __LAPACK_int lwork = 32 * N1;
            vector<double> work(lwork);
            left.assign(size_t(N1) * N1, 0.0);
            right.assign(size_t(N1) * N1, 0.0);
            sing.assign(N1, 0.0);
            dgesvd_(&all, &all, &nn, &nn, last.data(), &nn, sing.data(), left.data(), &nn, right.data(), &nn, work.data(),
                    &lwork, &info);
        } else {
            dgetrf_(&nn, &nn, last.data(), &nn, piv.data(), &info);
        }
        if (info) printf("reduced system info %d\n", int(info));
    }

    // g with dh = g . f, the row of the inverse that gives the half period; wrong spoils it for the check's control
    vector<double> h_row(bool wrong) const {
        const int m = 2 * n;
        vector<double> A(reduced), v(n + 1, 0.0), g(size_t(S) * n + 1, 0.0);
        vector<__LAPACK_int> p(n + 1);
        __LAPACK_int nn = n + 1, one = 1, info = 0;
        char tr = 'T';
        v[n] = 1;
        dgetrf_(&nn, &nn, A.data(), &nn, p.data(), &info);
        dgetrs_(&tr, &nn, &one, A.data(), &nn, p.data(), v.data(), &nn, &info);
        g[size_t(S) * n] = v[n];
        vector<double> act(v.begin(), v.begin() + n);
        for (int k = S - 1; k >= 1; k--) {
            vector<double> C(m, 0.0);
            std::copy(act.begin(), act.end(), C.begin() + n);
            apply(qr[k], tau[k], C.data(), m, n, 1, wrong ? 'T' : 'N');
            act.assign(C.begin(), C.begin() + n);
            std::copy(C.begin() + n, C.end(), g.begin() + size_t(k) * n);
        }
        std::copy(act.begin(), act.end(), g.begin());
        for (int k = 0; k < S; k++)
            for (int i = 0; i < n; i++) g[size_t(k) * n + i] *= w[size_t((k + 1) % S) * n + i];
        return g;
    }

    // f has S blocks of n and the phase entry; x gets d_0 ... d_{S-1}, dh
    void solve(const vector<double> &f0, vector<double> &x) const {
        const int m = 2 * n;
        vector<double> f(f0);
        for (int k = 0; k < S; k++)
            for (int i = 0; i < n; i++) f[size_t(k) * n + i] *= w[size_t((k + 1) % S) * n + i];
        vector<double> act(f.begin(), f.begin() + n);
        vector<vector<double>> z(S);
        for (int k = 1; k < S; k++) {
            vector<double> C(m);
            std::copy(act.begin(), act.end(), C.begin());
            std::copy(f.begin() + size_t(k) * n, f.begin() + size_t(k + 1) * n, C.begin() + n);
            apply(qr[k], tau[k], C.data(), m, n, 1);
            z[k].assign(C.begin(), C.begin() + n);
            act.assign(C.begin() + n, C.end());
        }
        int N1 = n + 1;
        vector<double> y(act);
        y.push_back(f[size_t(S) * n]);
        __LAPACK_int nn = N1, one = 1, info = 0;
        char tr = 'N';
        if (mu > 0) {
            vector<double> z2(N1), out(N1);
            cblas_dgemv(CblasColMajor, CblasTrans, N1, N1, 1.0, left.data(), N1, y.data(), 1, 0.0, z2.data(), 1);
            double m2 = mu * sing[0] * mu * sing[0];
            for (int i = 0; i < N1; i++) z2[i] *= sing[i] / (sing[i] * sing[i] + m2);
            cblas_dgemv(CblasColMajor, CblasTrans, N1, N1, 1.0, right.data(), N1, z2.data(), 1, 0.0, out.data(), 1);
            y = out;
        } else {
            dgetrs_(&tr, &nn, &one, last.data(), &nn, piv.data(), y.data(), &nn, &info);
        }
        x.assign(size_t(S) * n + 1, 0.0);
        std::copy(y.begin(), y.begin() + n, x.begin());
        double dh = y[n];
        x[size_t(S) * n] = dh;
        for (int k = S - 1; k >= 1; k--) {
            vector<double> r = z[k];
            cblas_dgemv(CblasColMajor, CblasNoTrans, n, n, -1.0, U[k].data(), n, x.data(), 1, 1.0, r.data(), 1);
            if (k < S - 1)
                cblas_dgemv(CblasColMajor, CblasNoTrans, n, n, -1.0, T[k].data(), n, &x[size_t(k + 1) * n], 1, 1.0,
                            r.data(), 1);
            for (int i = 0; i < n; i++) r[i] -= u[k][i] * dh;
            cblas_dtrsv(CblasColMajor, CblasUpper, CblasNoTrans, CblasNonUnit, n, qr[k].data(), m, r.data(), 1);
            std::copy(r.begin(), r.end(), x.begin() + size_t(k) * n);
        }
        for (int k = 0; k < S; k++)
            for (int i = 0; i < n; i++) x[size_t(k) * n + i] /= w[size_t(k) * n + i];
    }
};

// ---------------------------------------------------------------- diagnostics
// max over the pieces' starts of the momentum equation, which is not solved, and of the last Chebyshev coefficients
static void diagnose(const Ops &o, const State &st, double &mom, double &tail, double &gmax, double &a2cone) {
    int N = o.N, M = N - 1;
    mom = tail = gmax = a2cone = 0;
    for (auto &w : st.w) {
        vector<dd> f(2 * N), st_(N), sigt(N), ePs(N), Kes(N), DP(N);
        rhs(o, w.data(), f.data());
        Metric m;
        metric(o, w.data(), m);
        for (int j = 0; j < N; j++) st_[j] = w[j] * f[j] + o.y[j] * (w[N + j] * f[N + j]);
        matvec(o.I, st_.data(), sigt.data(), N);
        for (int j = 0; j < N; j++) ePs[j] = m.e[j] * sigt[j];
        matvec(o.K, ePs.data(), Kes.data(), N);
        matvec(o.D, m.P.data(), DP.data(), N);
        for (int j = 0; j < N; j++) {
            dd lt = sigt[j] - Kes[j] / m.P[j];
            dd ly = m.q[j] - DP[j] / m.P[j];
            dd r = dd{0.5, 0} * lt + o.y[j] * ly - o.y[j] * m.b[j] * w[N + j] * w[j];
            mom = std::max(mom, std::fabs(r.hi));
            gmax = std::max(gmax, std::fabs(std::log(m.e[j].hi / m.P[j].hi)));
        }
        a2cone = std::max(a2cone, (m.e[M] / m.P[M]).hi);
        for (int q = 0; q < 2; q++)
            for (int k = M - 5; k <= M; k++) {
                double c = 0;
                for (int j = 0; j <= M; j++)
                    c += w[q * N + j].hi * std::cos(M_PI * k * j / double(M)) * ((j == 0 || j == M) ? 0.5 : 1.0);
                tail = std::max(tail, std::fabs(c) * 2 / M);
            }
    }
}

// ---------------------------------------------------------------- Newton for all pieces and the period
int main(int argc, char **argv) {
    if (argc < 4) {
        fprintf(stderr, "polar OPS START OUT [--steps n] [--refine k:f,...] [--threads n] [--move s] [--scale s] [--maxit n]\n"
                        "      [--tol x] [--rtol x] [--mutate c] [--damp how] [--weight how] [--mu x]\n");
        return 2;
    }
    int steps = 16, threads = 5, maxit = 30;
    double move = 0, scale = 0, tol = 1e-22, mu = 0, rtol = 1e-12;
    std::string mutate = "none", damp = "natural", refine, weight = "none";
    for (int i = 4; i + 1 < argc; i += 2) {
        std::string k = argv[i];
        if (k == "--steps") steps = atoi(argv[i + 1]);
        else if (k == "--refine") refine = argv[i + 1];  // piece k takes f times the steps; k < 0 counts from the end
        else if (k == "--threads") threads = atoi(argv[i + 1]);
        else if (k == "--move") move = atof(argv[i + 1]);
        else if (k == "--scale") scale = atof(argv[i + 1]);
        else if (k == "--maxit") maxit = atoi(argv[i + 1]);
        else if (k == "--tol") tol = atof(argv[i + 1]);
        else if (k == "--mutate") mutate = argv[i + 1];
        else if (k == "--damp") damp = argv[i + 1];  // natural (next step shrinks), residual (residual shrinks), full
        else if (k == "--rtol") rtol = atof(argv[i + 1]);  // converged needs the residual below this and the step below --tol
        else if (k == "--mu") mu = atof(argv[i + 1]);    // Tikhonov damping of the reduced linear system
        else if (k == "--weight") weight = argv[i + 1];  // none, field (unknowns and equations relative to the field)
        else {
            fprintf(stderr, "unknown option %s\n", k.c_str());
            return 2;
        }
    }
    Ops o = load_ops(argv[1]);
    if (mutate == "ucoef") o.cu = 1.0001;
    else if (mutate == "vcoef") o.cv = 1.0001;
    else if (mutate != "none" && mutate != "adjoint") {
        fprintf(stderr, "unknown mutation %s\n", mutate.c_str());
        return 2;
    }
    State st = load_state(argv[2]);
    regrid(st, o);
    st.h = st.h * (dd{1, 0} + dd{move, 0});
    for (auto &p : st.w)
        for (auto &x : p) x = x * (dd{1, 0} + dd{scale, 0});
    if (st.S < 2) {
        fprintf(stderr, "S must be at least 2\n");
        return 2;
    }
    const int S = st.S, N = o.N, n = 2 * N, m = S * n + 1;
    vector<int> count(S, steps);
    for (const char *p = refine.c_str(); *p;) {
        int k, f, used;
        if (sscanf(p, "%d:%d%n", &k, &f, &used) != 2 || k < -S || k >= S || f < 1) {
            fprintf(stderr, "bad --refine %s\n", refine.c_str());
            return 2;
        }
        count[(k + S) % S] = f * steps;
        p += used + (p[used] == ',');
    }
    auto t0 = std::chrono::steady_clock::now();
    auto secs = [&] { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
    printf("M %d S %d map %g steps %d refine %s stages %d threads %d mutate %s move %g scale %g unknowns %d\n", N - 1, S, o.B,
           steps, refine.empty() ? "none" : refine.c_str(), o.s, threads, mutate.c_str(), move, scale, m);

    // phase condition: the first state stays orthogonal, around its start, to its own time derivative
    vector<dd> ref = st.w[0];
    vector<double> phase(n);
    {
        vector<dd> f(n);
        rhs(o, ref.data(), f.data());
        double norm = 0;
        for (int k = 0; k < n; k++) norm += f[k].hi * f[k].hi;
        for (int k = 0; k < n; k++) phase[k] = f[k].hi / std::sqrt(norm);
    }

    Cyclic lin;
    lin.n = n;
    lin.S = S;
    lin.mu = mu;
    vector<double> unit(n, 1.0);  // v counts as z v near the center
    for (int i = 0; i < N; i++) unit[N + i] = std::sqrt(o.dy[i] + o.dy[1]);
    auto set_weights = [&] {  // field: relative to the largest |field| at that y or farther out
        lin.w.assign(size_t(S) * n, 1.0);
        for (int k = 0; k < S; k++)
            for (int q = 0; q < 2; q++) {
                double env = 1;
                for (int i = N - 1; i >= 0; i--) {
                    int at = q * N + i;
                    if (weight == "field") env = std::max(env, std::fabs(st.w[k][at].hi) * unit[at]);
                    lin.w[size_t(k) * n + at] = unit[at] / env;
                }
            }
    };
    auto residual = [&](const State &x, vector<double> &r, vector<Flow> &fl, bool tangent) {
        fl.assign(S, Flow{});
        parallel_for(S, threads, [&](int k) {
            fl[k] = integrate(o, x.w[k], x.h / dd{double(S) * count[k], 0}, count[k], 1.0 / (double(S) * count[k]), tangent);
        });
        r.assign(m, 0.0);
        for (int k = 0; k < S; k++) {
            if (!fl[k].ok) return false;
            for (int i = 0; i < n; i++) {
                dd d = k + 1 < S ? fl[k].end[i] - x.w[k + 1][i] : fl[k].end[i] + x.w[0][i];
                r[size_t(k) * n + i] = d.hi;
            }
        }
        dd ph{};
        for (int i = 0; i < n; i++) ph = ph + (x.w[0][i] - ref[i]) * dd{phase[i], 0};
        r[m - 1] = ph.hi;
        return true;
    };
    vector<double> r;
    auto assemble = [&](const vector<Flow> &fl) {
        vector<const double *> M(S);
        vector<vector<double>> c(S, vector<double>(n));
        for (int k = 0; k < S; k++) {
            M[k] = fl[k].M.data();
            c[k].assign(fl[k].M.end() - n, fl[k].M.end());
        }
        set_weights();
        lin.factor(M, c, phase);
        if (getenv("POLAR_DRIFT") && mu == 0) {  // how far the period moves per unit of residual, and exit
            vector<double> g = lin.h_row(mutate == "adjoint"), f(m), x;
            double one = 0, two = 0, here = 0;
            for (int i = 0; i < m - 1; i++) {  // the last entry is the phase condition
                one += std::fabs(g[i]);
                two += g[i] * g[i];
                here -= g[i] * r[i];
                f[i] = g[i] < 0 ? -1 : 1;
            }
            lin.solve(f, x);
            bool ok = std::fabs(x[m - 1] - one) < 1e-2 * one;
            printf("drift: period moves %.3e per unit of residual at worst, %.3e for random signs; this state's residual moves it "
                   "by %.1e; solve %.3e %s\n",
                   2 * one, 2 * std::sqrt(two), 2 * here, 2 * x[m - 1], ok ? "agrees" : "DISAGREES");
            std::exit(ok ? 0 : 1);
        }
        if (getenv("POLAR_LINEAR")) {  // is the linear solve accurate, and is the system near singular
            const int N1 = n + 1;
            vector<double> f(m), x, A(lin.reduced), sv(N1), work(8 * N1), vt(size_t(N1) * N1), dummy(1);
            for (int i = 0; i < m; i++) f[i] = std::sin(1.0 + i);
            lin.solve(f, x);
            double worst = 0, big = 0;
            for (int k = 0; k < S; k++)
                for (int i = 0; i < n; i++) {
                    double v = c[k][i] * x[m - 1];
                    for (int j = 0; j < n; j++) v += M[k][i + size_t(j) * n] * x[size_t(k) * n + j];
                    v += k + 1 < S ? -x[size_t(k + 1) * n + i] : x[i];
                    worst = std::max(worst, std::fabs(v - f[size_t(k) * n + i]));
                }
            for (double v : x) big = std::max(big, std::fabs(v));
            char no = 'N', all = 'A';
            __LAPACK_int nn = N1, one = 1, lwork = 8 * N1, info = 0;
            dgesvd_(&no, &all, &nn, &nn, A.data(), &nn, sv.data(), dummy.data(), &one, vt.data(), &nn, work.data(),
                    &lwork, &info);
            if (getenv("POLAR_SV"))
                for (int i = 0; i < 40 && i < N1; i++) printf("sv %d %.3e\n", N1 - 1 - i, sv[N1 - 1 - i] / sv[0]);
            printf("linear: residual %.2e for solution %.2e; reduced singular values %.2e ... %.2e %.2e %.2e\n", worst,
                   big, sv[0], sv[N1 - 3], sv[N1 - 2], sv[N1 - 1]);
            for (int r = N1 - 1; r >= N1 - 2; r--) {
                int at = 0, atv = o.N;
                for (int i = 1; i < o.N; i++)
                    if (std::fabs(vt[r + size_t(i) * N1]) > std::fabs(vt[r + size_t(at) * N1])) at = i;
                for (int i = o.N; i < n; i++)
                    if (std::fabs(vt[r + size_t(i) * N1]) > std::fabs(vt[r + size_t(atv) * N1])) atv = i;
                printf("  weak direction: U %.2e at y %.4f, v %.2e at y %.4f, dh %.2e\n", vt[r + size_t(at) * N1],
                       o.dy[at], vt[r + size_t(atv) * N1], o.dy[atv - o.N], vt[r + size_t(n) * N1]);
            }
        }
    };
    auto solve = [&](const vector<double> &r, vector<double> &dx) {
        vector<double> f(r);
        for (double &v : f) v = -v;
        lin.solve(f, dx);
    };
    auto norm = [](const vector<double> &v) {
        double a = 0;
        for (double x : v) a = std::isfinite(x) ? std::max(a, std::fabs(x)) : HUGE_VAL;
        return a;
    };
    // size of a step in the fields: U, and z v = e^-tau phi_r, which is what a step in v changes
    auto size_of = [&](const vector<double> &dx) {
        vector<double> w(dx);
        for (int k = 0; k < S; k++)
            for (int i = 0; i < o.N; i++) w[size_t(k) * n + o.N + i] *= std::sqrt(o.dy[i] + 1e-3);
        if (weight == "field")
            for (size_t i = 0; i < size_t(S) * n; i++) w[i] = dx[i] * lin.w[i];
        return norm(w);
    };
    auto moved = [&](const vector<double> &dx, double lam) {
        State x = st;
        for (int k = 0; k < S; k++)
            for (int i = 0; i < n; i++) x.w[k][i] = x.w[k][i] + dd{lam * dx[size_t(k) * n + i], 0};
        x.h = x.h + dd{lam * dx[m - 1], 0};
        return x;
    };

    vector<double> dx, rt, dxt;
    vector<Flow> fl, flt;
    if (const char *path = getenv("POLAR_RES")) {  // the residual of the start alone: y, U, v for every piece
        if (!residual(st, r, fl, false)) return 1;
        FILE *f = fopen(path, "w");
        for (int k = 0; k < S; k++)
            for (int i = 0; i < o.N; i++)
                fprintf(f, "%d %.17g %.10e %.10e\n", k, o.dy[i], r[size_t(k) * n + i], r[size_t(k) * n + o.N + i]);
        fclose(f);
        printf("residual of the start: max %.6e  (%.0f s)\n", norm(r), secs());
        return 0;
    }
    if (!residual(st, r, fl, true)) {
        printf("the start cannot be integrated\n");
        return 1;
    }
    if (getenv("POLAR_PIECES")) {  // where the start's residual sits
        for (int k = 0; k < S; k++) {
            int at = 0;
            for (int i = 1; i < n; i++)
                if (std::fabs(r[size_t(k) * n + i]) > std::fabs(r[size_t(k) * n + at])) at = i;
            double g = 0;
            for (double v : fl[k].M) g = std::max(g, std::fabs(v));
            printf("piece %d: |res| %.3e in %c at node %d (y %.4f), largest transfer entry %.2e\n", k,
                   std::fabs(r[size_t(k) * n + at]), at < N ? 'U' : 'v', at % N, o.dy[at % N], g);
        }
    }
    if (const char *d = getenv("POLAR_DUMP")) {  // one piece's residual and end state against y
        int k = atoi(d);
        for (int i = 0; i < o.N; i++)
            printf("dump %.6e %.6e %.6e %.10g %.10g\n", o.dy[i], r[size_t(k) * n + i], r[size_t(k) * n + o.N + i],
                   fl[k].end[i].hi, fl[k].end[o.N + i].hi);
    }
    assemble(fl);
    bool fresh = true, converged = false;
    solve(r, dx);
    auto check_step = [&] {  // J dx = -r, against differences of the residual along dx
        if (!getenv("POLAR_FD")) return;
        for (double eps : {1.0, 0.1, 0.01, 1e-3, 1e-5, 1e-7, 1e-9}) {
            vector<double> re;
            vector<Flow> fe;
            if (!residual(moved(dx, eps), re, fe, false)) continue;
            double worst = 0;
            for (int i = 0; i < m; i++) worst = std::max(worst, std::fabs((re[i] - r[i]) / eps + r[i]));
            printf("difference %g: |dr/eps + r| %.3e of |r| %.3e\n", eps, worst, norm(r));
        }
    };
    check_step();
    printf("start: max|res| %.3e max|step| %.3e period %.20g  (%.0f s)\n", norm(r), size_of(dx), 2 * st.h.hi, secs());
    fflush(stdout);
    for (int it = 1; it <= maxit; it++) {
        double lam = 1, size = size_of(dx);
        State x;
        bool ok = false;
        for (; lam > 1e-3; lam /= 2) {
            x = moved(dx, lam);
            if (residual(x, rt, flt, false)) {
                solve(rt, dxt);
                bool down = damp == "full" ? std::isfinite(size_of(dxt))
                            : damp == "residual" ? norm(rt) < (1 - lam / 4) * norm(r) || size_of(dxt) < tol
                                                 : size_of(dxt) < (1 - lam / 4) * size || size_of(dxt) < tol;
                if (down) {
                    ok = true;
                    break;
                }
            }
            if (!fresh) break;
        }
        if (!ok) {
            if (fresh) {
                printf("no descent; floor max|step| %.3e\n", size);
                break;
            }
        } else {
            st = x;
            r = rt;
            save_state(argv[3], st);
        }
        double rate = ok ? size_of(dxt) / size : 1;
        dd P = st.h + st.h;
        printf("it %d lambda %g %s: max|res| %.3e max|step| %.3e next %.3e period %.17g %+.3e  (%.0f s)\n", it,
               ok ? lam : 0, fresh ? "new J" : "chord", norm(r), size, ok ? size_of(dxt) : size, P.hi, P.lo, secs());
        fflush(stdout);
        if (ok && size_of(dxt) < tol && norm(r) < rtol) {
            converged = true;
            break;
        }
        if (ok && lam == 1 && rate < 0.05) {
            dx = dxt;
            fresh = false;
        } else {
            if (!residual(st, r, fl, true)) break;
            assemble(fl);
            solve(r, dx);
            fresh = true;
            check_step();
        }
    }
    double mom, tail, gmax, a2cone;
    diagnose(o, st, mom, tail, gmax, a2cone);
    save_state(argv[3], st);
    dd P = st.h + st.h;
    printf("%s period %.17g %+.6e max|res| %.3e momentum %.3e tail %.3e max|ln a^2| %.3f a^2(cone) %.3f seconds %.0f\n",
           converged ? "converged" : "NOT converged", P.hi, P.lo, norm(r), mom, tail, gmax, a2cone, secs());
    return converged ? 0 : 1;
}
