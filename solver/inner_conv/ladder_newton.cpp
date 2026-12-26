// ladder_newton.cpp: Newton's method for the convergent center series at D = infinity, by recursion in high precision
// (#1326).
//
// The equations are those of conv_v.py at 1/n = 0 in v = u/(u + a), cut at the harmonics M (odd) and M + 1 (even) and
// at the power J with Y_(J+1) = 0.  Newton acts on every coefficient of Y and Z and on omega.  Its linear system is
// solved by the recursion in the power, for one particular part, one driven by omega and 2K - 1 homogeneous ones
// (K = (M + 1)/2), and Y_(J+1) = 0 fixes their weights.  These parts grow, the high harmonics by hundreds of decades.
// So whenever one passes 2^GROW, the parts are combined by elimination with complete pivoting on the newest power: the
// fast ones are scaled down and taken out of the slow ones.  Their first rows then vanish and are skipped.  Every
// number stays below 2^(64 IL - 1), and the rounding is 2^(-64 FL).  The solution itself is ill-conditioned: an error
// in the equations moves it by about 1e4 times its size at solution 9, 1e13 at 20 and 1e29 at 40 (LADDER_NOISE=1e-30
// shows it).  FL must leave room for that.
//
// The time goes into three sums over all parts: the products with the iterate over earlier powers, taken in blocks of
// powers, the transforms between harmonics and grid, and the eliminations.  Each is a product of matrices, done exactly
// by residues with the dgemm of a BLAS.
//
// Build (GMP, MPFR and a BLAS; FL = 4 is enough up to solution 67, 5 to 90, 6 to 100):
//     clang++ -O3 -mcpu=native -std=c++17 -DFL=4 -I/opt/homebrew/include -L/opt/homebrew/lib ladder_newton.cpp
//         -o ladder_newton -lmpfr -lgmp -framework Accelerate
//
// Usage: ladder_newton IN OUT [hold=0|1] [threads=1] [steps=12] [tol=1e-20]
// IN, OUT: "M J a", omega, then for each power j = 0..J the re and im of the K harmonics of Y_j and then of Z_j.
// hold=1 keeps A = Y_(0,1) and omega and leaves the first harmonic of Y_(J+1) free.  It stops when a step it has taken
// is below tol and the residual below 1e-12.  Prints the residual, the step, the number of eliminations and the time,
// and with hold=1 also g, the first harmonic of Y_(J+1), whose zeros in the plane of A and omega are the solutions.
// Without convergence it exits 1 and writes nothing.
// Three controls, set in the environment: LADDER_GUESS=1 also stops on a next step only estimated from the last two,
// which accepts wrong states (ladder_climb.py polish must report them); LADDER_FAULT=1 puts an error of 1e-6 into one
// coefficient of a product, which conv_v.py must find; LADDER_FAULT=2 leaves omega's weights out of the elimination,
// and the solver must exit 1.
#ifdef __APPLE__
#define ACCELERATE_NEW_LAPACK
#include <Accelerate/Accelerate.h>
#else
#include <cblas.h>
#endif
#include <gmp.h>
#include <mpfr.h>
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numeric>
#include <string>
#include <thread>
#include <vector>

#ifndef FL
#define FL 4
#endif
#ifndef IL
#define IL 3
#endif
#ifndef GROW
#define GROW (64 * IL - 68)
#endif
constexpr int N = FL + IL;
typedef unsigned __int128 u128;
typedef __int128 i128;
typedef uint64_t u64;
struct Fx {
    u64 d[N];
};

static inline void add(Fx& r, const Fx& a, const Fx& b) {
    u128 c = 0;
    for (int i = 0; i < N; i++) {
        c += (u128)a.d[i] + b.d[i];
        r.d[i] = (u64)c;
        c >>= 64;
    }
}
static inline void neg(Fx& r, const Fx& a) {
    u128 c = 1;
    for (int i = 0; i < N; i++) {
        c += (u64)~a.d[i];
        r.d[i] = (u64)c;
        c >>= 64;
    }
}
static inline void sub(Fx& r, const Fx& a, const Fx& b) {
    u128 c = 1;
    for (int i = 0; i < N; i++) {
        c += (u128)a.d[i] + (u64)~b.d[i];
        r.d[i] = (u64)c;
        c >>= 64;
    }
}
static inline bool isneg(const Fx& a) { return a.d[N - 1] >> 63; }

// column c of the products x_l y_l, l < n, summed as low and high halves; the top words carry the signs
template <int c>
static inline void column(const Fx* x, const Fx* y, int n, ptrdiff_t dx, ptrdiff_t dy, i128& lo, i128& hi) {
    constexpr int i0 = c < N ? 0 : c - N + 1, i1 = c < N ? c : N - 1;
    u128 L = 0;
    i128 H = 0;
    for (int l = 0; l < n; l++, x += dx, y += dy) {
#pragma clang loop unroll(full)
        for (int i = i0; i <= i1; i++) {
            if (i == N - 1 || c - i == N - 1) {
                i128 p = i == N - 1 ? (c - i == N - 1 ? (i128)(int64_t)x->d[i] * (int64_t)y->d[c - i]
                                                      : (i128)(int64_t)x->d[i] * (i128)y->d[c - i])
                                    : (i128)x->d[i] * (i128)(int64_t)y->d[c - i];
                L += (u64)p;
                H += (int64_t)(p >> 64);
            } else {
                u128 p = (u128)x->d[i] * y->d[c - i];
                L += (u64)p;
                H += (u64)(p >> 64);
            }
        }
    }
    lo = (i128)L;
    hi = H;
}
template <int c>
static inline void columns(const Fx* x, const Fx* y, int n, ptrdiff_t dx, ptrdiff_t dy, i128 carry, Fx& r) {
    if constexpr (c < N + FL && c < 2 * N - 1) {
        i128 lo, hi;
        column<c>(x, y, n, dx, dy, lo, hi);
        lo += carry;
        if constexpr (c >= FL) r.d[c - FL] = (u64)lo;
        columns<c + 1>(x, y, n, dx, dy, (lo >> 64) + hi, r);
    } else if constexpr (c < N + FL) {
        r.d[c - FL] = (u64)carry;
        columns<c + 1>(x, y, n, dx, dy, carry >> 64, r);
    }
}
// sum of x_l y_l over l < n, y going forward or back; the columns below FL - 1 are left out, an error of n N 2^-64 ulp
static inline Fx dot(const Fx* x, const Fx* y, int n, ptrdiff_t dx = 1, ptrdiff_t dy = 1) {
    Fx r;
    columns<(FL > 1 ? FL - 1 : 0)>(x, y, n, dx, dy, 0, r);
    return r;
}
static inline Fx mul(const Fx& a, const Fx& b) { return dot(&a, &b, 1); }
static Fx muli(const Fx& a, long k) {
    Fx r;
    bool n = isneg(a);
    Fx b = a;
    if (n) neg(b, a);
    u128 c = 0;
    u64 m = k < 0 ? -k : k;
    for (int i = 0; i < N; i++) {
        c += (u128)b.d[i] * m;
        r.d[i] = (u64)c;
        c >>= 64;
    }
    if (n != (k < 0)) neg(r, r);
    return r;
}
static Fx divi(const Fx& a, u64 m) {
    Fx b = a, r;
    bool n = isneg(a);
    if (n) neg(b, a);
    u128 c = 0;
    for (int i = N - 1; i >= 0; i--) {
        c = (c << 64) | b.d[i];
        r.d[i] = (u64)(c / m);
        c %= m;
    }
    if (n) neg(r, r);
    return r;
}
// sum over l of x_l y_(k-l), l0 <= l <= k
static Fx conv(const Fx* x, const Fx* y, int k, int l0) {
    if (l0 > k) return Fx{};
    return dot(x + l0, y + (k - l0), k - l0 + 1, 1, -1);
}

static Fx from(mpfr_t x) {
    mpz_t z;
    mpz_init(z);
    mpfr_t t;
    mpfr_init2(t, 64 * N + 64);
    mpfr_mul_2si(t, x, 64 * FL, MPFR_RNDN);
    mpfr_get_z(z, t, MPFR_RNDN);
    Fx r;
    memset(&r, 0, sizeof r);
    size_t c;
    bool n = mpz_sgn(z) < 0;
    mpz_abs(z, z);
    if (mpz_sizeinbase(z, 2) > 64 * N - 1) {
        puts("overflow");
        exit(1);
    }
    mpz_export(r.d, &c, -1, 8, 0, 0, z);
    if (n) neg(r, r);
    mpz_clear(z);
    mpfr_clear(t);
    return r;
}
static void to(mpfr_t x, const Fx& a) {
    Fx b = a;
    bool n = isneg(a);
    if (n) neg(b, a);
    mpz_t z;
    mpz_init(z);
    mpz_import(z, N, -1, 8, 0, 0, b.d);
    mpfr_set_z(x, z, MPFR_RNDN);
    mpfr_mul_2si(x, x, -64 * FL, MPFR_RNDN);
    if (n) mpfr_neg(x, x, MPFR_RNDN);
    mpz_clear(z);
}
static double dbl(const Fx& a) {
    mpfr_t x;
    mpfr_init2(x, 64);
    to(x, a);
    double r = mpfr_get_d(x, MPFR_RNDN);
    mpfr_clear(x);
    return r;
}
static Fx fromi(u64 k) {
    Fx r;
    memset(&r, 0, sizeof r);
    r.d[FL] = k;
    return r;
}
static Fx fromd(double v) {
    mpfr_t x;
    mpfr_init2(x, 64);
    mpfr_set_d(x, v, MPFR_RNDN);
    Fx r = from(x);
    mpfr_clear(x);
    return r;
}

static bool small(const Fx& a) {  // below 2^8 units of the last place
    u64 s = isneg(a) ? ~(u64)0 : 0;
    for (int i = 1; i < N; i++)
        if (a.d[i] != s) return false;
    return (a.d[0] ^ s) < 256;
}

template <class F>
static void parallel(int T, int n, F f) {
    if (T < 2 || n < 2) {
        for (int i = 0; i < n; i++) f(i);
        return;
    }
    std::atomic<int> next{0};
    auto run = [&] {
        for (int i; (i = next++) < n;) f(i);
    };
    std::vector<std::thread> th;
    for (int t = 1; t < T; t++) th.emplace_back(run);
    run();
    for (auto& t : th) t.join();
}

// Exact products of matrices of such numbers: residues modulo 22-bit primes, one product of doubles for each prime, and
// the Chinese remainder theorem.  The number of primes follows from the size of the entries.
constexpr int PMAX = (128 * FL + 64 * IL + 64) / 22 + 2, D0 = 4 * FL - 3, ND = 4 * (FL + N) - D0, LOT = 128;
struct Moduli {
    double p[PMAX], ip[PMAX], in[4 * N * PMAX];           // the primes, their inverses, and 2^(16 d) modulo each
    std::vector<double> weight[PMAX + 1], out[PMAX + 1];  // for the first n primes: the inverse of P/p_j and its digits
    Moduli() {
        int n = 0;
        for (long q = (1 << 22) - 1; n < PMAX; q -= 2) {
            bool prime = true;
            for (long d = 3; d * d <= q && prime; d += 2) prime = q % d != 0;
            if (prime) p[n] = q, ip[n++] = 1.0 / q;
        }
        for (int j = 0; j < PMAX; j++) {
            long q = p[j], x = 1;
            for (int d = 0; d < 4 * N; d++, x = x * 65536 % q) in[d * PMAX + j] = x > q / 2 ? x - q : x;
        }
        mpz_t P, Q, r;
        mpz_inits(P, Q, r, (mpz_ptr)0);
        for (int n = 1; n <= PMAX; n++) {
            weight[n].resize(n);
            out[n].resize((n + 1) * ND);
            mpz_set_ui(P, 1);
            for (int j = 0; j < n; j++) mpz_mul_ui(P, P, (unsigned long)p[j]);
            for (int j = 0; j <= n; j++) {
                if (j < n) {
                    mpz_divexact_ui(Q, P, (unsigned long)p[j]);
                    mpz_set_ui(r, (unsigned long)p[j]);
                    mpz_invert(r, Q, r);
                    double w = mpz_get_d(r);
                    weight[n][j] = w > p[j] / 2 ? w - p[j] : w;
                } else
                    mpz_neg(Q, P);  // the digits of -P, taken from the sum
                bool minus = mpz_sgn(Q) < 0;
                mpz_abs(Q, Q);
                mpz_tdiv_q_2exp(Q, Q, 16 * D0);
                for (int d = 0; d < ND; d++) {
                    double v = mpz_fdiv_ui(Q, 65536);
                    out[n][j * ND + d] = minus ? -v : v;
                    mpz_tdiv_q_2exp(Q, Q, 16);
                }
            }
        }
        mpz_clears(P, Q, r, (mpz_ptr)0);
    }
};
static const Moduli mod;
static inline double reduce(double x, int j) { return x - mod.p[j] * __builtin_rint(x * mod.ip[j]); }
static void gemm(int a, int b, int c, const double* A, int la, const double* B, int lb, double* C, int lc, bool more) {
    cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, a, c, b, 1, A, la, B, lb, more, C, lc);
}
struct Extent {  // of the largest number seen, in bits
    u64 w[N] = {};
    void see(const Fx& a) {
        u64 s = isneg(a) ? ~(u64)0 : 0;
        for (int i = 0; i < N; i++) w[i] |= a.d[i] ^ s;
    }
    int bits() const {
        for (int i = N - 1; i >= 0; i--)
            if (w[i]) return 64 * i + 64 - __builtin_clzll(w[i]);
        return 0;
    }
};
static int needed(int bits_a, int bits_b, int terms) {
    int n = (int)((bits_a + bits_b + log2(terms + 1) + 3) / 21.99) + 1;
    if (n > PMAX || terms > 1900) {
        puts("the product of two matrices is too large");
        exit(1);
    }
    return n;
}
template <class Get>
static void residues(int count, int np, Get get, double* out, size_t plane) {  // out[j * plane + x]
    double dig[LOT * 4 * N], tmp[LOT * PMAX];
    for (int x0 = 0; x0 < count; x0 += LOT) {
        int len = std::min(LOT, count - x0);
        for (int x = 0; x < len; x++) {
            uint16_t u[4 * N];
            memcpy(u, get(x0 + x).d, sizeof u);
            for (int d = 0; d < 4 * N - 1; d++) dig[x * 4 * N + d] = u[d];
            dig[x * 4 * N + 4 * N - 1] = (int16_t)u[4 * N - 1];
        }
        gemm(len, 4 * N, np, dig, 4 * N, mod.in, PMAX, tmp, np, false);
        for (int j = 0; j < np; j++)
            for (int x = 0; x < len; x++) out[j * plane + x0 + x] = reduce(tmp[x * np + j], j);
    }
}
template <class Put>
static void rebuild(int count, int np, const double* in, size_t plane, Put put) {  // the products, at FL words again
    double c[LOT * (PMAX + 1)], dig[LOT * ND];
    const double *weight = mod.weight[np].data(), *out = mod.out[np].data();
    for (int x0 = 0; x0 < count; x0 += LOT) {
        int len = std::min(LOT, count - x0);
        double q[LOT] = {};
        for (int j = 0; j < np; j++)
            for (int x = 0; x < len; x++) {
                double r = reduce(reduce(in[j * plane + x0 + x], j) * weight[j], j);
                c[x * (np + 1) + j] = r;
                q[x] += r * mod.ip[j];
            }
        for (int x = 0; x < len; x++) c[x * (np + 1) + np] = __builtin_rint(q[x]);
        gemm(len, np + 1, ND, c, np + 1, out, ND, dig, ND, false);
        for (int x = 0; x < len; x++) {
            const double* v = dig + x * ND;
            i128 s = ((i128)(int64_t)v[0] << 16) + ((i128)(int64_t)v[1] << 32) + ((i128)(int64_t)v[2] << 48);
            Fx r;
            for (int w = 0; w < N; w++) {
                const double* u = v + 3 + 4 * w;
                s = (s >> 64) + (int64_t)u[0] + ((i128)(int64_t)u[1] << 16) + ((i128)(int64_t)u[2] << 32) +
                    ((i128)(int64_t)u[3] << 48);
                r.d[w] = (u64)s;
            }
            put(x0 + x, r);
        }
    }
}
struct Table {  // a fixed matrix a x c and its residues
    int a = 0, c = 0, bits = 0;
    std::vector<double> r;
    void set(int a_, int c_, const std::vector<Fx>& x) {
        a = a_, c = c_;
        Extent s;
        for (const Fx& v : x) s.see(v);
        bits = s.bits();
        r.resize((size_t)a * c * PMAX);
        residues(a * c, PMAX, [&](int i) -> const Fx& { return x[i]; }, r.data(), (size_t)a* c);
    }
};
// put(r, c) = sum over k of get(r, k) B(k, c), for the k and c in the two lists
template <class Get, class Put>
static void multiply(int rows, const Table& B, const std::vector<int>& ins, const std::vector<int>& outs, Get get,
                     Put put) {
    const int a = ins.size(), c = outs.size();
    const bool whole = a == B.a && c == B.c;
    Extent s;
    for (int r = 0; r < rows; r++)
        for (int k : ins) s.see(get(r, k));
    int np = needed(s.bits(), B.bits, a);
    size_t pa = (size_t)rows * a, pc = (size_t)rows * c;
    std::vector<double> x(pa * np), y(pc * np), b(whole ? 0 : (size_t)a * c);
    residues(pa, np, [&](int i) -> const Fx& { return get(i / a, ins[i % a]); }, x.data(), pa);
    for (int j = 0; j < np; j++) {
        const double* u = &B.r[(size_t)j * B.a * B.c];
        if (!whole) {
            for (int k = 0; k < a; k++)
                for (int l = 0; l < c; l++) b[(size_t)k * c + l] = u[(size_t)ins[k] * B.c + outs[l]];
            u = b.data();
        }
        gemm(rows, a, c, &x[j * pa], a, u, c, &y[j * pc], c, false);
    }
    rebuild(pc, np, y.data(), pc, [&](int i, const Fx& v) { put(i / c, outs[i % c], v); });
}
static std::vector<int> all(int n) {
    std::vector<int> x(n);
    std::iota(x.begin(), x.end(), 0);
    return x;
}
static void apply(int T, int rows, const std::vector<Fx>& A, const Table& B, std::vector<Fx>& C) {  // C = A B
    C.resize((size_t)rows * B.c);
    int jobs = std::min(rows, T > 1 ? 2 * T : 1);
    const std::vector<int> ins = all(B.a), outs = all(B.c);
    parallel(T, jobs, [&](int job) {
        int r0 = (long)rows * job / jobs, n = (long)rows * (job + 1) / jobs - r0;
        const Fx* a = &A[(size_t)r0 * B.a];
        Fx* c = &C[(size_t)r0 * B.c];
        multiply(
            n, B, ins, outs, [&](int r, int k) -> const Fx& { return a[(size_t)r * B.a + k]; },
            [&](int r, int k, const Fx& v) { c[(size_t)r * B.c + k] = v; });
    });
}

int fault = 0;    // 1: an error in the equations, 2: one in the elimination
int M, K, G, Ke;  // K odd harmonics, Ke even ones, G points on half a period
typedef std::vector<Fx> Vec;
Vec co, so, ce, se;  // cos and -sin of mu theta_i, odd and even mu; [mu * G + i]
Vec to_, te_;        // the same by point: [i * 2 m + 2 mu], [i * 2 m + 2 mu + 1], without the even mean
Fx half_a, two_a, inv_G;
Table even_even, to_odd, from_odd;  // of a function on the grid: its even part, its odd harmonics, and back

struct Field {
    Vec g;
    int S = 0;
    void init(int J) {
        S = J + 3;
        g.assign((size_t)G * S, Fx{});
    }
    Fx* at(int i) { return &g[(size_t)i * S]; }
    const Fx* at(int i) const { return &g[(size_t)i * S]; }
};
struct Run {
    Field Y, Z, B, E, c;
    std::vector<Vec> y, z;
    int first = 0;  // the rows below it are zero
    Fx dw{}, dr{};  // the weights of omega's column and of the residual that drive this part
    void init(int J, bool coefficients) {
        for (Field* f : {&Y, &Z, &B, &E, &c}) f->init(J);
        y.assign(J + 3, coefficients ? Vec(2 * K, Fx{}) : Vec());
        z = y;
    }
    Field* field(int f) { return f == 0 ? &Y : f == 1 ? &Z : f == 2 ? &B : f == 3 ? &E : &c; }
};

static void project(const Vec& f, Vec& h, bool odd, int T = 1) {
    int m = odd ? K : Ke;
    const Fx *C = odd ? co.data() : ce.data(), *S = odd ? so.data() : se.data();
    h.resize(2 * m);
    parallel(T, m, [&](int k) {
        h[2 * k] = mul(dot(f.data(), C + k * G, G), inv_G);
        h[2 * k + 1] = mul(dot(f.data(), S + k * G, G), inv_G);
    });
}
static void grid(const Vec& h, Vec& f, bool odd, int T = 1) {  // 2 Re sum h_mu e^(i mu theta), the mean once
    int m = odd ? 2 * K : 2 * (Ke - 1);
    f.resize(G);
    parallel(T, G, [&](int i) {
        f[i] = dot(h.data() + (odd ? 0 : 2), (odd ? to_ : te_).data() + (size_t)i * m, m);
        add(f[i], f[i], f[i]);
        if (!odd) add(f[i], f[i], h[0]);
    });
}
static void put(Field& F, int k, const Vec& f) {
    for (int i = 0; i < G; i++) F.at(i)[k] = f[i];
}

// (s + 2k + i mu w) a_k - 2 (k - 1) a_(k-1), and i mu weight b_k more when b is given
static Vec lhs(const std::vector<Vec>& a, int k, int s, const Fx& w, const std::vector<Vec>* b,
               const Fx* weight = nullptr) {
    Vec q(2 * K);
    Fx p;
    for (int j = 0; j < K; j++) {
        int mu = 2 * j + 1;
        Fx re = muli(a[k][2 * j], s + 2 * k), im = muli(a[k][2 * j + 1], s + 2 * k);
        p = muli(mul(w, a[k][2 * j + 1]), mu);
        sub(re, re, p);
        p = muli(mul(w, a[k][2 * j]), mu);
        add(im, im, p);
        if (b) {
            p = muli(mul(*weight, (*b)[k][2 * j + 1]), mu);
            sub(re, re, p);
            p = muli(mul(*weight, (*b)[k][2 * j]), mu);
            add(im, im, p);
        }
        if (k) {
            p = muli(a[k - 1][2 * j], 2 * (k - 1));
            sub(re, re, p);
            p = muli(a[k - 1][2 * j + 1], 2 * (k - 1));
            sub(im, im, p);
        }
        q[2 * j] = re;
        q[2 * j + 1] = im;
    }
    return q;
}
// row k + 1 of c, from the even part f of the sum of E_l c_(k-l)
static void next_c(Field& F, int k, const Fx* f) {
    for (int i = 0; i < G; i++) {
        Fx *c = F.at(i), x = mul(half_a, f[i]), p = muli(c[k], 2 * k);
        add(x, x, p);
        if (k) {
            p = muli(c[k - 1], k - 1);
            sub(x, x, p);
        }
        c[k + 1] = divi(x, k + 1);
    }
}
static void metric(int k, Run& v, int T) {  // row k of E = P(Y^2/2) and row k + 1 of c
    Vec f(G), h;
    parallel(T, G, [&](int i) { f[i] = divi(conv(v.Y.at(i), v.Y.at(i), k, 0), 2); });
    project(f, h, false, T);
    if (fault == 1 && k == 3) {
        Fx x = mul(h[2], fromd(1e-6));
        add(h[2], h[2], x);
    }
    grid(h, f, false, T);
    put(v.E, k, f);
    parallel(T, G, [&](int i) { f[i] = conv(v.E.at(i), v.c.at(i), k, 0); });
    project(f, h, false, T);
    grid(h, f, false, T);
    next_c(v.c, k, f.data());
}
static Vec product(const Field& a, const Field& b, int k, int T) {  // P of the sum of a_l b_(k-l)
    Vec f(G), h;
    parallel(T, G, [&](int i) { f[i] = conv(a.at(i), b.at(i), k, 0); });
    project(f, h, true, T);
    return h;
}
static void values(Run& v, int J, int T, const Fx& w, std::vector<Vec>& R1,
                   std::vector<Vec>& R2) {  // all products of the iterate, and the residuals
    Vec f;
    for (int i = 0; i < G; i++) v.c.at(i)[0] = fromi(1);
    for (int k = 0; k <= J; k++) {
        grid(v.y[k], f, true, T);
        put(v.Y, k, f);
        grid(v.z[k], f, true, T);
        put(v.Z, k, f);
    }
    for (int k = 0; k <= J; k++) metric(k, v, T);
    for (int k = 0; k <= J; k++) {
        Vec b = product(v.E, v.Y, k, T);
        Fx x, p;
        for (int j = 0; j < 2 * K; j++) {
            x = muli(v.y[k + 1][j], k + 1);
            p = muli(v.y[k][j], 2 * k);
            sub(x, x, p);
            if (k) {
                p = muli(v.y[k - 1][j], k - 1);
                add(x, x, p);
            }
            x = mul(two_a, x);
            add(b[j], b[j], x);
        }
        grid(b, f, true, T);
        put(v.B, k, f);
        R1[k] = lhs(v.y, k, 1, w, nullptr);
        R2[k] = lhs(v.z, k, 2, w, nullptr);
        Vec h1 = product(v.c, v.Z, k, T), h2 = product(v.c, v.B, k, T);
        for (int j = 0; j < 2 * K; j++) {
            sub(R1[k][j], R1[k][j], h1[j]);
            sub(R2[k][j], R2[k][j], h2[j]);
        }
    }
}
// The sums of the linearized equations: each is the even or odd part of these products of a tangent and a value.
constexpr int Y_ = 0, Z_ = 1, B_ = 2, E_ = 3, C_ = 4, BLOCK = 32, SUB = 8;
static const std::vector<std::pair<int, int>> SUMS[5] = {
    {{Y_, Y_}}, {{E_, C_}, {C_, E_}}, {{C_, Z_}, {Z_, C_}}, {{C_, B_}, {B_, C_}}, {{E_, Y_}, {Y_, E_}}};
struct Linear {
    std::vector<Run>& part;
    Run& v;
    int J, T, m, k0 = 0, k1 = 0;  // the block starts at k0, its part that is not yet in the sums at k1
    std::vector<double> r[5];     // the residues of the values, [(i * PMAX + j) * (J + 3) + k]
    int bits = 0;
    Vec sums;  // of the rows below k0, for the rows of this block: [((i * 5 + sum) * BLOCK + row) * m + part]
    Vec F, H;
    Linear(std::vector<Run>& p, Run& v_, int J_, int T_) : part(p), v(v_), J(J_), T(T_), m(p.size()) {
        sums.assign((size_t)G * 5 * BLOCK * m, Fx{});
        F.resize((size_t)m * G);
        for (auto& x : r) x.resize((size_t)G * PMAX * (J + 3));
        std::vector<Extent> s(5 * G);
        parallel(T, 5 * G, [&](int job) {
            const Fx* x = v.field(job / G)->at(job % G);
            for (int k = 0; k < J + 3; k++) s[job].see(x[k]);
            residues(
                J + 3, PMAX, [&](int k) -> const Fx& { return x[k]; }, &r[job / G][(size_t)(job % G) * PMAX * (J + 3)],
                J + 3);
        });
        for (Extent& x : s) bits = std::max(bits, x.bits());
    }
    Fx* sum(int i, int s, int row) { return &sums[(((size_t)i * 5 + s) * BLOCK + row) * m]; }
    // k starts a block: the sums of its rows over all rows below k, or over the last SUB rows inside a block
    void block(int k) {
        const int from = k % BLOCK ? k - SUB : 0;
        k1 = k;
        if (!from) k0 = k;
        int b = std::min(k0 + BLOCK, J + 1) - k, l0 = k;
        for (const Run& t : part) l0 = std::min(l0, t.first);
        l0 = std::max(l0, from);
        std::vector<int> by = all(m);  // the parts that start first come first
        std::sort(by.begin(), by.end(), [&](int p, int q) { return part[p].first < part[q].first; });
        parallel(T, G, [&](int i) {
            Extent s;
            std::vector<const Fx*> h(m);
            for (int f = 0; f < 5; f++)
                for (int p = 0; p < m; p++)
                    for (int l = std::max(l0, part[p].first); l < k; l++) s.see(part[p].field(f)->at(i)[l]);
            constexpr int LEN = 64;
            const int np = needed(s.bits(), bits, 2 * (k - l0) + 1), W = 5 * b, most = std::min(LEN, k - l0);
            const size_t plane = (size_t)m * W;
            std::vector<double> out(plane * np), x((size_t)m * most * np), y((size_t)most * b);
            for (int f = 0; f < 5; f++) {
                for (int p = 0; p < m; p++) h[p] = part[by[p]].field(f)->at(i);
                for (int e = k; e > l0; e -= LEN) {  // the rows below e, the newest first
                    const int len = std::min(LEN, e - l0);
                    int parts = 0;
                    while (parts < m && part[by[parts]].first < e) parts++;
                    if (!parts) break;
                    const size_t area = (size_t)parts * len;
                    residues(area, np, [&](int q) -> const Fx& { return h[q / len][e - 1 - q % len]; }, x.data(), area);
                    for (int s = 0; s < 5; s++)
                        for (auto [tan, val] : SUMS[s]) {
                            if (tan != f) continue;
                            for (int j = 0; j < np; j++) {
                                const double* u = &r[val][((size_t)i * PMAX + j) * (J + 3)] + k - e + 1;
                                for (int l = 0; l < len; l++) memcpy(&y[(size_t)l * b], u + l, b * sizeof(double));
                                gemm(parts, len, b, &x[j * area], len, y.data(), b, &out[j * plane + s * b], W, true);
                            }
                        }
                }
            }
            rebuild(plane, np, out.data(), plane, [&](int q, const Fx& x) {
                Fx& r = sum(i, q % W / b, k - k0 + q % b)[by[q / W]];
                if (from)
                    add(r, r, x);
                else
                    r = x;
            });
        });
    }
    void gather(int s, int k) {
        parallel(T, m, [&](int p) {
            Run& t = part[p];
            int l0 = std::max(k1, t.first);
            for (int i = 0; i < G; i++) {
                Fx f = sum(i, s, k - k0)[p];
                for (auto [tan, val] : SUMS[s]) {
                    Fx x = conv(t.field(tan)->at(i), v.field(val)->at(i), k, l0);
                    add(f, f, x);
                }
                F[(size_t)p * G + i] = f;
            }
        });
    }
    void put_all(int f, int k) {
        for (int p = 0; p < m; p++)
            for (int i = 0; i < G; i++) part[p].field(f)->at(i)[k] = H[(size_t)p * G + i];
    }
    // row k of every part, and its Y_(k+1)
    void row(int k, const Fx& w, const std::vector<Vec>& R1, const std::vector<Vec>& R2) {
        const int n = 2 * K;
        gather(0, k);
        apply(T, m, F, even_even, H);
        put_all(E_, k);
        gather(1, k);
        apply(T, m, F, even_even, H);
        for (int p = 0; p < m; p++) next_c(part[p].c, k, &H[(size_t)p * G]);
        for (int s = 2; s < 4; s++) {  // t.Z_k and t.B_k are still 0 here, so their products with c_0 stay out
            gather(s, k);
            apply(T, m, F, to_odd, H);
            Vec Q((size_t)m * n);
            for (int p = 0; p < m; p++) {
                Run& t = part[p];
                Vec q = s == 2 ? lhs(t.y, k, 1, w, &v.y, &t.dw) : lhs(t.z, k, 2, w, &v.z, &t.dw);
                for (int j = 0; j < n; j++) {
                    sub(q[j], q[j], H[(size_t)p * n + j]);
                    Fx x = mul(t.dr, (s == 2 ? R1 : R2)[k][j]);
                    add(q[j], q[j], x);
                    Q[(size_t)p * n + j] = q[j];
                }
                (s == 2 ? t.z[k] : t.y[k + 1]) = q;
            }
            apply(T, m, Q, from_odd, H);
            put_all(s == 2 ? Z_ : B_, k);
        }
        gather(4, k);
        apply(T, m, F, to_odd, H);
        Vec Q((size_t)m * n);
        for (int p = 0; p < m; p++) {
            Run& t = part[p];
            for (int j = 0; j < n; j++) {
                Fx x, q;
                sub(x, t.y[k + 1][j], H[(size_t)p * n + j]);
                x = mul(half_a, x);
                q = muli(t.y[k][j], 2 * k);
                add(x, x, q);
                if (k) {
                    q = muli(t.y[k - 1][j], k - 1);
                    sub(x, x, q);
                }
                Q[(size_t)p * n + j] = t.y[k + 1][j] = divi(x, k + 1);
            }
            if (k > 1) Vec().swap(t.y[k - 2]);
            if (k > 1) Vec().swap(t.z[k - 2]);
        }
        apply(T, m, Q, from_odd, H);
        put_all(Y_, k + 1);
    }
};

struct Num {
    mpfr_t x;
    Num() {
        mpfr_init2(x, 64 * N);
        mpfr_set_zero(x, 1);
    }
    Num(const Num& o) {
        mpfr_init2(x, 64 * N);
        mpfr_set(x, o.x, MPFR_RNDN);
    }
    Num& operator=(const Num& o) {
        mpfr_set(x, o.x, MPFR_RNDN);
        return *this;
    }
    ~Num() { mpfr_clear(x); }
};

// Combine the parts after row k by elimination on Y_(k+1), pivots from the harmonics r0 up while they exceed 1.  The
// last part is the particular one: it takes multiples of the others and never serves as a pivot.
static int eliminate(Linear& L, int k, int r0, int T) {
    int n = 2 * K, m = L.m;
    std::vector<Run*> P(m);
    for (int p = 0; p < m; p++) P[p] = &L.part[p];
    std::vector<std::vector<Num>> W(n, std::vector<Num>(m)), C(m, std::vector<Num>(m));  // C[p][q]: part p in new q
    for (int q = 0; q < m; q++) {
        for (int r = 0; r < n; r++) to(W[r][q].x, P[q]->y[k + 1][r]);
        mpfr_set_ui(C[q][q].x, 1, MPFR_RNDN);
    }
    std::vector<int> order;
    std::vector<char> row(n), used(m);
    Num s, u;
    for (;;) {
        int pr = -1, pq = -1;
        for (int r = r0; r < n; r++)
            for (int q = 0; q < m - 1; q++)
                if (!row[r] && !used[q] && mpfr_cmpabs(W[r][q].x, pr < 0 ? s.x : W[pr][pq].x) > 0) pr = r, pq = q;
        if (pr < 0 || mpfr_cmpabs_ui(W[pr][pq].x, 1) <= 0) break;
        row[pr] = used[pq] = 1;
        order.push_back(pq);
        mpfr_ui_div(u.x, 1, W[pr][pq].x, MPFR_RNDN);
        for (int r = 0; r < n; r++) mpfr_mul(W[r][pq].x, W[r][pq].x, u.x, MPFR_RNDN);
        for (int p : order) mpfr_mul(C[p][pq].x, C[p][pq].x, u.x, MPFR_RNDN);
        for (int q = 0; q < m; q++) {
            if (used[q]) continue;
            mpfr_set(u.x, W[pr][q].x, MPFR_RNDN);
            for (int r = 0; r < n; r++) {
                mpfr_mul(s.x, u.x, W[r][pq].x, MPFR_RNDN);
                mpfr_sub(W[r][q].x, W[r][q].x, s.x, MPFR_RNDN);
            }
            for (int p : order) {
                mpfr_mul(s.x, u.x, C[p][pq].x, MPFR_RNDN);
                mpfr_sub(C[p][q].x, C[p][q].x, s.x, MPFR_RNDN);
            }
        }
        mpfr_set_zero(s.x, 1);
    }
    Vec c((size_t)m * m, Fx{});
    for (int q = 0; q < m; q++) {
        for (int p : order) c[(size_t)p * m + q] = from(C[p][q].x);
        if (!used[q]) c[(size_t)q * m + q] = fromi(1);
    }
    Table mix;
    mix.set(m, m, c);
    auto line = [&](auto get) {  // one number of every part
        Vec in(m);
        for (int q = 0; q < m; q++) in[q] = get(q);
        for (int q = 0; q < m; q++) get(q) = dot(in.data(), &c[q], m, 1, m);
    };
    parallel(T, n, [&](int j) {
        line([&](int q) -> Fx& { return P[q]->y[k + 1][j]; });
        line([&](int q) -> Fx& { return P[q]->y[k][j]; });
        line([&](int q) -> Fx& { return P[q]->z[k][j]; });
    });
    if (fault != 2) line([&](int q) -> Fx& { return P[q]->dw; });
    line([&](int q) -> Fx& { return P[q]->dr; });
    constexpr int LEN = 64;
    int l0 = k + 2, ahead = std::min(BLOCK, L.J + 1 - L.k0) - (k + 1 - L.k0);  // the rows of the sums still to come
    for (Run* t : P) l0 = std::min(l0, t->first);
    const std::vector<int> every = all(m);
    std::vector<int> start(m, k + 2);  // of the new parts
    for (int q = 0; q < m; q++) {
        if (!used[q]) start[q] = P[q]->first;
        for (int p : order)
            if (!mpfr_zero_p(C[p][q].x)) start[q] = std::min(start[q], P[p]->first);
    }
    int pieces = (k + 2 - l0 + LEN - 1) / LEN;
    std::vector<std::vector<int>> low((size_t)5 * G * pieces, std::vector<int>(m, k + 2));
    parallel(T, 5 * G * (pieces + 1), [&](int job) {
        int f = job % 5, i = job / 5 % G, piece = job / 5 / G;
        if (piece == pieces) {
            if (ahead > 0) {
                Fx* x = L.sum(i, f, k + 1 - L.k0);
                multiply(
                    ahead, mix, every, every, [&](int r, int q) -> const Fx& { return x[(size_t)r * m + q]; },
                    [&](int r, int q, const Fx& v) { x[(size_t)r * m + q] = v; });
            }
            return;
        }
        std::vector<Fx*> h(m);
        std::vector<int> ins, outs;
        const int end = std::min(l0 + (piece + 1) * LEN, k + 2);
        for (int q = 0; q < m; q++) {
            h[q] = P[q]->field(f)->at(i) + l0 + piece * LEN;
            if (P[q]->first < end) ins.push_back(q);
            if (start[q] < end) outs.push_back(q);
        }
        multiply(
            end - l0 - piece * LEN, mix, ins, outs, [&](int r, int q) -> const Fx& { return h[q][r]; },
            [&](int r, int q, const Fx& v) {
                if (small(v))
                    h[q][r] = Fx{};
                else {
                    h[q][r] = v;
                    low[job][q] = std::min(low[job][q], l0 + piece * LEN + r);
                }
            });
    });
    for (int q = 0; q < m; q++) {
        int o = k + 2;
        for (auto& x : low) o = std::min(o, x[q]);
        P[q]->first = o;
    }
    return order.size();
}

int main(int argc, char** argv) {
    if (argc < 3) {
        puts("ladder_newton IN OUT [hold=0|1] [threads=1] [steps=12] [tol=1e-20]");
        return 2;
    }
    setenv("VECLIB_MAXIMUM_THREADS", "1", 0);
    fault = getenv("LADDER_FAULT") ? atoi(getenv("LADDER_FAULT")) : 0;
    const bool guess = getenv("LADDER_GUESS");
    const double noise = getenv("LADDER_NOISE") ? atof(getenv("LADDER_NOISE")) : 0;
    bool H = argc > 3 && atoi(argv[3]);
    int T = argc > 4 ? atoi(argv[4]) : 1, steps = argc > 5 ? atoi(argv[5]) : 12, J;
    const double tol = argc > 6 ? atof(argv[6]) : 1e-20;
    double a;
    FILE* fp = fopen(argv[1], "r");
    static char buf[4096];
    if (!fp || fscanf(fp, "%d %d %lf", &M, &J, &a) != 3) {
        puts("no input");
        return 2;
    }
    K = (M + 1) / 2;
    Ke = K + 1;
    G = (3 * M + 5) / 2;
    int n = 2 * K;
    Num tmp;
    auto rd = [&](Fx& r) {
        if (fscanf(fp, "%4000s", buf) != 1) {
            puts("short input");
            exit(2);
        }
        mpfr_set_str(tmp.x, buf, 10, MPFR_RNDN);
        r = from(tmp.x);
    };
    Fx w;
    rd(w);
    std::vector<Vec> y(J + 3, Vec(n, Fx{})), z = y;
    for (int k = 0; k <= J; k++) {
        for (Fx& x : y[k]) rd(x);
        for (Fx& x : z[k]) rd(x);
    }
    fclose(fp);
    mpfr_set_d(tmp.x, a, MPFR_RNDN);
    mpfr_div_ui(tmp.x, tmp.x, 2, MPFR_RNDN);
    half_a = from(tmp.x);
    mpfr_ui_div(tmp.x, 1, tmp.x, MPFR_RNDN);
    two_a = from(tmp.x);
    {
        mpfr_t p, q, s, c;
        mpfr_inits2(64 * N + 64, p, q, s, c, (mpfr_ptr)0);
        mpfr_const_pi(p, MPFR_RNDN);
        mpfr_set_ui(q, 1, MPFR_RNDN);
        mpfr_div_ui(q, q, G, MPFR_RNDN);
        inv_G = from(q);
        auto fill = [&](Vec& C, Vec& S, Vec& by, int m, int m0, int skip) {
            C.resize(m * G);
            S.resize(m * G);
            by.resize((size_t)2 * (m - skip) * G);
            for (int k = 0; k < m; k++)
                for (int i = 0; i < G; i++) {
                    mpfr_mul_ui(q, p, (unsigned long)(m0 + 2 * k) * i % (2 * G), MPFR_RNDN);
                    mpfr_div_ui(q, q, G, MPFR_RNDN);
                    mpfr_sin_cos(s, c, q, MPFR_RNDN);
                    mpfr_neg(s, s, MPFR_RNDN);
                    C[k * G + i] = from(c);
                    S[k * G + i] = from(s);
                    if (k < skip) continue;
                    by[(size_t)2 * (m - skip) * i + 2 * (k - skip)] = C[k * G + i];
                    by[(size_t)2 * (m - skip) * i + 2 * (k - skip) + 1] = S[k * G + i];
                }
        };
        fill(co, so, to_, K, 1, 0);
        fill(ce, se, te_, Ke, 0, 1);
        mpfr_clears(p, q, s, c, (mpfr_ptr)0);
        Vec A((size_t)n * G), B((size_t)G * n), E((size_t)G * G);
        for (int i = 0; i < G; i++) {
            for (int j = 0; j < n; j++) {
                const Fx& x = to_[(size_t)i * n + j];
                add(A[(size_t)j * G + i], x, x);
                B[(size_t)i * n + j] = mul(x, inv_G);
            }
            Vec f(G, Fx{}), h;
            f[i] = fromi(1);
            project(f, h, false);
            grid(h, f, false);
            for (int l = 0; l < G; l++) E[(size_t)i * G + l] = f[l];
        }
        from_odd.set(n, G, A);
        to_odd.set(G, n, B);
        even_even.set(G, G, E);
    }
    double prev = 0;
    int rc = 1, o = H ? 2 : 0, m = n - o;
    std::vector<Run> part(m + 1);  // part p starts from harmonic p + o; part 1 of a free solve is driven by omega
    for (int it = 0; it < steps; it++) {
        auto t0 = std::chrono::steady_clock::now();
        Run v;
        v.init(J, false);
        v.y = y;
        v.z = z;
        std::vector<Vec> R1(J + 1), R2(J + 1);
        values(v, J, T, w, R1, R2);
        double res = 0;
        for (int k = 0; k <= J; k++)
            for (int j = 0; j < n; j++) {
                res = std::max(res, std::max(fabs(dbl(R1[k][j])), fabs(dbl(R2[k][j]))) / (1 + 2 * k));
                for (Fx* r : {&R1[k][j], &R2[k][j]})
                    if (noise) {
                        Fx e = fromd(noise * (2 * drand48() - 1));
                        add(*r, *r, e);
                    }
            }
        for (int p = 0; p <= m; p++) {
            Run& t = part[p];
            t.init(J, false);
            t.first = 0;
            t.dw = t.dr = Fx{};
            t.y[0].assign(n, Fx{});
            if (p == m)
                t.dr = fromi(1);
            else if (p + o == 1)
                t.dw = fromi(1);
            else
                t.y[0][p + o] = fromi(1);
            Vec f;
            grid(t.y[0], f, true);
            put(t.Y, 0, f);
        }
        int count = 0;
        double grown = 0, spent = 0, ahead = 0;
        Linear lin(part, v, J, T);
        for (int k = 0; k <= J; k++) {
            if (k && k % SUB == 0) {
                auto t1 = std::chrono::steady_clock::now();
                lin.block(k);
                ahead += std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count();
            }
            lin.row(k, w, R1, R2);
            double top = 0;
            for (const Run& t : part)
                for (const Fx& x : t.y[k + 1]) top = std::max(top, fabs(dbl(x)));
            if (top > ldexp(1, 64 * IL - 24)) {
                printf("a part reaches %.1e in one row: too large for IL %d, GROW %d\n", top, IL, GROW);
                return 1;
            }
            if (k < J && top > ldexp(1, GROW)) {
                auto t1 = std::chrono::steady_clock::now();
                eliminate(lin, k, o, T);
                spent += std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count();
                count++;
                grown += log10(top);
            }
        }
        std::vector<std::vector<Num>> A(m, std::vector<Num>(m + 1));
        for (int r = 0; r < m; r++) {
            for (int c = 0; c <= m; c++) to(A[r][c].x, part[c].y[J + 1][r + o]);
            mpfr_neg(A[r][m].x, A[r][m].x, MPFR_RNDN);
        }
        Num q, s;
        for (int c = 0; c < m; c++) {
            int pv = c;
            for (int r = c; r < m; r++)
                if (mpfr_cmpabs(A[r][c].x, A[pv][c].x) > 0) pv = r;
            std::swap(A[c], A[pv]);
            for (int r = 0; r < m; r++)
                if (r != c) {
                    mpfr_div(q.x, A[r][c].x, A[c][c].x, MPFR_RNDN);
                    for (int k = c; k <= m; k++) {
                        mpfr_mul(s.x, q.x, A[c][k].x, MPFR_RNDN);
                        mpfr_sub(A[r][k].x, A[r][k].x, s.x, MPFR_RNDN);
                    }
                }
        }
        Vec al(m + 1);  // the weights of the parts
        for (int r = 0; r < m; r++) {
            mpfr_div(q.x, A[r][m].x, A[r][r].x, MPFR_RNDN);
            al[r] = from(q.x);
        }
        al[m] = fromi(1);
        std::vector<Vec> dy(J + 1), dz(J + 1);
        parallel(T, 2 * (J + 1), [&](int job) {
            int k = job / 2;
            Vec f(G), x(m + 1);
            for (int i = 0; i < G; i++) {
                for (int p = 0; p <= m; p++) x[p] = (job % 2 ? part[p].Z : part[p].Y).at(i)[k];
                f[i] = dot(x.data(), al.data(), m + 1);
            }
            project(f, (job % 2 ? dz : dy)[k], true);
        });
        Fx sw{}, x;
        for (int p = 0; p <= m; p++) {
            x = mul(al[p], part[p].dw);
            add(sw, sw, x);
        }
        double big = 0, c0 = 1e-300;
        for (int k = 0; k <= J; k++)
            for (int j = 0; j < n; j++) big = std::max(big, fabs(dbl(dy[k][j])));
        for (int j = 0; j < n; j++)
            c0 = std::max(c0, fabs(dbl(dy[0][j])));  // limits the step, with omega; the late powers follow the center
        double lam = std::min(1.0, std::min(0.5 / c0, 0.1 / (fabs(dbl(sw)) + 1e-300)));
        Fx L = fromd(lam);
        for (int k = 0; k <= J; k++)
            for (int j = 0; j < n; j++) {
                x = lam < 1 ? mul(L, dy[k][j]) : dy[k][j];
                add(y[k][j], y[k][j], x);
                x = lam < 1 ? mul(L, dz[k][j]) : dz[k][j];
                add(z[k][j], z[k][j], x);
            }
        x = lam < 1 ? mul(L, sw) : sw;
        add(w, w, x);
        std::chrono::duration<double> sec = std::chrono::steady_clock::now() - t0;
        printf("it %d%s  |R| %.2e  step %.2e  center %.2e  d omega %.2e  A %.15f  omega %.15f\n", it, H ? " held" : "",
               res, big, c0, dbl(sw), dbl(y[0][0]), dbl(w));
        printf("   %.1f s, of it %.1f in %d eliminations over %.0f decades and %.1f in the sums over earlier blocks\n",
               sec.count(), spent, count, grown, ahead);
        fflush(stdout);
        if (H) {
            Fx g[2];
            for (int j = 0; j < 2; j++) {
                g[j] = Fx{};
                for (int p = 0; p <= m; p++) {
                    x = mul(al[p], part[p].y[J + 1][j]);
                    add(g[j], g[j], x);
                }
            }
            printf("g %.15e %.15e\n", dbl(g[0]), dbl(g[1]));
        }
        if (!(big < 1e60)) break;
        // only a step taken counts: at solution 55 a residual of 1e-14 was still followed by a step of 5e-5
        if (big < tol || (guess && it && lam == 1 && big < 1e-6 && big * (big / prev) * (big / prev) < tol)) {
            Run u;  // small steps alone do not show that the equations hold
            u.init(J, false);
            u.y = y;
            u.z = z;
            values(u, J, T, w, R1, R2);
            res = 0;
            for (int k = 0; k <= J; k++)
                for (int j = 0; j < n; j++) {
                    res = std::max(res, fabs(dbl(R1[k][j])) / (1 + 2 * k));
                    if (!(H && k == J && j < 2)) res = std::max(res, fabs(dbl(R2[k][j])) / (1 + 2 * k));
                }
            rc = !(res < 1e-12);
            printf("%s |R| %.2e\n", rc ? "one more step:" : "solved to", res);
            if (!rc) break;
        }
        prev = big;
    }
    if (rc) {
        puts("no convergence, nothing written");
        return rc;
    }
    FILE* fo = fopen(argv[2], "w");
    fprintf(fo, "%d %d %.17g\n", M, J, a);
    auto wr = [&](const Fx& r) {
        to(tmp.x, r);
        mpfr_fprintf(fo, "%.*Re\n", 19 * FL + 3, tmp.x);
    };
    wr(w);
    for (int k = 0; k <= J; k++) {
        for (Fx& r : y[k]) wr(r);
        for (Fx& r : z[k]) wr(r);
    }
    fclose(fo);
    return 0;
}
