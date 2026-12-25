// ladder_newton.cpp: Newton's method for the convergent center series at D = infinity, by recursion in high precision
// (#1326).
//
// The equations are those of conv_v.py at 1/n = 0 in v = u/(u + a), cut at the harmonics M (odd) and M + 1 (even) and
// at the power J with Y_(J+1) = 0.  Newton acts on every coefficient of Y and Z and on omega.  Its linear system is
// solved by the recursion in the power, for one particular part, one driven by omega and 2K - 1 homogeneous ones
// (K = (M + 1)/2), and Y_(J+1) = 0 fixes their weights.  These parts grow, the high harmonics by hundreds of decades.
// So whenever one passes 2^GROW, the parts are combined by elimination with complete pivoting on the newest power: the
// fast ones are scaled down and taken out of the slow ones.  Every number stays below 2^(64 IL - 1), and the rounding
// is 2^(GROW - 64 FL) of the newest power.  The solution itself is ill-conditioned: an error in the equations moves it
// by about 1e4 times its size at solution 9, 1e10 at 16 (LADDER_NOISE=1e-30 shows it).  FL must leave room for that.
//
// Build (GMP and MPFR; FL = 4 is enough up to solution 40, 6 to 80):
//     clang++ -O3 -mcpu=native -std=c++17 -DFL=4 -I/opt/homebrew/include -L/opt/homebrew/lib ladder_newton.cpp
//         -o ladder_newton -lmpfr -lgmp
//
// Usage: ladder_newton IN OUT [hold=0|1] [threads=1] [steps=12]
// IN, OUT: "M J a", omega, then for each power j = 0..J the re and im of the K harmonics of Y_j and then of Z_j.
// hold=1 keeps A = Y_(0,1) and omega and leaves the first harmonic of Y_(J+1) free.  Prints the residual, the step, the
// number of eliminations and the time, and with hold=1 also g, the first harmonic of Y_(J+1), whose zeros in the plane
// of A and omega are the solutions.  Without convergence it exits 1 and writes nothing.
// Two controls: LADDER_FAULT=1 in the environment puts an error of 1e-6 into one coefficient of a product, which
// conv_v.py must find; LADDER_FAULT=2 leaves omega's weights out of the elimination, and the solver must exit 1.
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
#include <string>
#include <thread>
#include <vector>

#ifndef FL
#define FL 4
#endif
#ifndef IL
#define IL 2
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
static inline void column(const Fx* x, const Fx* y, int n, int step, i128& lo, i128& hi) {
    constexpr int i0 = c < N ? 0 : c - N + 1, i1 = c < N ? c : N - 1;
    u128 L = 0;
    i128 H = 0;
    for (int l = 0; l < n; l++, x++, y += step) {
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
static inline void columns(const Fx* x, const Fx* y, int n, int step, i128 carry, Fx& r) {
    if constexpr (c < N + FL && c < 2 * N - 1) {
        i128 lo, hi;
        column<c>(x, y, n, step, lo, hi);
        lo += carry;
        if constexpr (c >= FL) r.d[c - FL] = (u64)lo;
        columns<c + 1>(x, y, n, step, (lo >> 64) + hi, r);
    } else if constexpr (c < N + FL) {
        r.d[c - FL] = (u64)carry;
        columns<c + 1>(x, y, n, step, carry >> 64, r);
    }
}
// sum of x_l y_l over l < n, y going forward or back; the columns below FL - 1 are left out, an error of n N 2^-64 ulp
static inline Fx dot(const Fx* x, const Fx* y, int n, int step = 1) {
    Fx r;
    columns<(FL > 1 ? FL - 1 : 0)>(x, y, n, step, 0, r);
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
    return dot(x + l0, y + (k - l0), k - l0 + 1, -1);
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

int fault = 0;    // 1: an error in the equations, 2: one in the elimination
int M, K, G, Ke;  // K odd harmonics, Ke even ones, G points on half a period
typedef std::vector<Fx> Vec;
Vec co, so, ce, se;  // cos and -sin of mu theta_i, odd and even mu; [mu * G + i]
Vec to_, te_;        // the same by point: [i * 2 m + 2 mu], [i * 2 m + 2 mu + 1], without the even mean
Fx half_a, two_a, inv_G;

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

static void project(const Vec& f, Vec& h, bool odd) {
    int m = odd ? K : Ke;
    const Fx *C = odd ? co.data() : ce.data(), *S = odd ? so.data() : se.data();
    h.resize(2 * m);
    for (int k = 0; k < m; k++) {
        h[2 * k] = mul(dot(f.data(), C + k * G, G), inv_G);
        h[2 * k + 1] = mul(dot(f.data(), S + k * G, G), inv_G);
    }
}
static void grid(const Vec& h, Vec& f, bool odd) {  // 2 Re sum h_mu e^(i mu theta), the mean once
    int m = odd ? 2 * K : 2 * (Ke - 1);
    f.resize(G);
    for (int i = 0; i < G; i++) {
        f[i] = dot(h.data() + (odd ? 0 : 2), (odd ? to_ : te_).data() + (size_t)i * m, m);
        add(f[i], f[i], f[i]);
        if (!odd) add(f[i], f[i], h[0]);
    }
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
// row k of E = P(Y^2/2) and row k + 1 of c, or of their tangents r about the values v
static void metric(int k, Run& v, Run* t) {
    Run& r = t ? *t : v;
    Vec f(G), h;
    Fx x, p;
    for (int i = 0; i < G; i++)
        f[i] = t ? conv(t->Y.at(i), v.Y.at(i), k, t->first) : divi(conv(v.Y.at(i), v.Y.at(i), k, 0), 2);
    project(f, h, false);
    if (fault == 1 && !t && k == 3) {
        x = mul(h[2], fromd(1e-6));
        add(h[2], h[2], x);
    }
    grid(h, f, false);
    put(r.E, k, f);
    for (int i = 0; i < G; i++) {
        f[i] = conv(r.E.at(i), v.c.at(i), k, r.first);
        if (t) {
            x = conv(t->c.at(i), v.E.at(i), k, t->first);
            add(f[i], f[i], x);
        }
    }
    project(f, h, false);
    grid(h, f, false);
    for (int i = 0; i < G; i++) {
        Fx* c = r.c.at(i);
        x = mul(half_a, f[i]);
        p = muli(c[k], 2 * k);
        add(x, x, p);
        if (k) {
            p = muli(c[k - 1], k - 1);
            sub(x, x, p);
        }
        c[k + 1] = divi(x, k + 1);
    }
}
// P of the sum of a_l b_(k-l), or of a_l db_(k-l) + da_l b_(k-l) for the tangents, which are zero below `first`
static Vec product(const Field& a, const Field& b, const Field* da, const Field* db, int k, int first) {
    Vec f(G), h;
    Fx x;
    for (int i = 0; i < G; i++) {
        f[i] = db ? conv(db->at(i), a.at(i), k, first) : conv(a.at(i), b.at(i), k, 0);
        if (da) {
            x = conv(da->at(i), b.at(i), k, first);
            add(f[i], f[i], x);
        }
    }
    project(f, h, true);
    return h;
}
static void values(Run& v, int J, const Fx& w, std::vector<Vec>& R1,
                   std::vector<Vec>& R2) {  // all products of the iterate, and the residuals
    Vec f;
    for (int i = 0; i < G; i++) v.c.at(i)[0] = fromi(1);
    for (int k = 0; k <= J; k++) {
        grid(v.y[k], f, true);
        put(v.Y, k, f);
        grid(v.z[k], f, true);
        put(v.Z, k, f);
    }
    for (int k = 0; k <= J; k++) metric(k, v, nullptr);
    for (int k = 0; k <= J; k++) {
        Vec b = product(v.E, v.Y, nullptr, nullptr, k, 0);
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
        grid(b, f, true);
        put(v.B, k, f);
        R1[k] = lhs(v.y, k, 1, w, nullptr);
        R2[k] = lhs(v.z, k, 2, w, nullptr);
        Vec h1 = product(v.c, v.Z, nullptr, nullptr, k, 0), h2 = product(v.c, v.B, nullptr, nullptr, k, 0);
        for (int j = 0; j < 2 * K; j++) {
            sub(R1[k][j], R1[k][j], h1[j]);
            sub(R2[k][j], R2[k][j], h2[j]);
        }
    }
}
// row k of a solution t of the linearized equations about v, and its Y_(k+1)
static void linear(Run& v, Run& t, int k, const Fx& w, const std::vector<Vec>& R1, const std::vector<Vec>& R2) {
    Vec f;
    Fx x, p;
    metric(k, v, &t);
    Vec q = lhs(t.y, k, 1, w, &v.y, &t.dw),
        h = product(v.c, v.Z, &t.c, &t.Z, k, t.first);  // t.Z_k is still 0 here, so c_0 dZ_k stays out
    for (int j = 0; j < 2 * K; j++) {
        sub(q[j], q[j], h[j]);
        x = mul(t.dr, R1[k][j]);
        add(q[j], q[j], x);
    }
    t.z[k] = q;
    grid(q, f, true);
    put(t.Z, k, f);
    q = lhs(t.z, k, 2, w, &v.z, &t.dw);
    h = product(v.c, v.B, &t.c, &t.B, k, t.first);
    for (int j = 0; j < 2 * K; j++) {
        sub(q[j], q[j], h[j]);
        x = mul(t.dr, R2[k][j]);
        add(q[j], q[j], x);
    }
    grid(q, f, true);
    put(t.B, k, f);
    h = product(v.E, v.Y, &t.E, &t.Y, k, t.first);
    t.y[k + 1].resize(2 * K);
    for (int j = 0; j < 2 * K; j++) {
        sub(x, q[j], h[j]);
        x = mul(half_a, x);
        p = muli(t.y[k][j], 2 * k);
        add(x, x, p);
        if (k) {
            p = muli(t.y[k - 1][j], k - 1);
            sub(x, x, p);
        }
        t.y[k + 1][j] = divi(x, k + 1);
    }
    grid(t.y[k + 1], f, true);
    put(t.Y, k + 1, f);
    if (k > 1) Vec().swap(t.y[k - 2]);
    if (k > 1) Vec().swap(t.z[k - 2]);
}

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
static int eliminate(std::vector<Run*>& P, int k, int r0, int T) {
    int n = 2 * K, m = P.size();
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
    int S = order.size();
    std::vector<int> depth(m, S), first(m);  // part q is made of the first depth[q] pivots, and of itself
    for (int i = 0; i < S; i++) depth[order[i]] = i;
    std::vector<Vec> c(m, Vec(S + 1));
    for (int q = 0; q < m; q++) {
        first[q] = P[q]->first;
        for (int i = 0; i < depth[q]; i++) {
            c[q][i] = from(C[order[i]][q].x);
            first[q] = std::min(first[q], P[order[i]]->first);
        }
        c[q][depth[q]] = from(C[q][q].x);  // 1 for a part that is no pivot
    }
    auto mix = [&](auto get) {  // one number of every part
        Vec in(S);
        std::vector<Fx> out(m);
        for (int i = 0; i < S; i++) in[i] = get(order[i]);
        for (int q = 0; q < m; q++) {
            if (used[q])
                out[q] = dot(in.data(), c[q].data(), depth[q] + 1);
            else {
                out[q] = dot(in.data(), c[q].data(), S);
                add(out[q], out[q], get(q));
            }
        }
        for (int q = 0; q < m; q++) get(q) = out[q];
    };
    for (int j = 0; j < n; j++) {
        mix([&](int q) -> Fx& { return P[q]->y[k + 1][j]; });
        mix([&](int q) -> Fx& { return P[q]->y[k][j]; });
        mix([&](int q) -> Fx& { return P[q]->z[k][j]; });
    }
    if (fault != 2) mix([&](int q) -> Fx& { return P[q]->dw; });
    std::vector<std::vector<int>> low(5 * G, std::vector<int>(m, k + 2));
    int l0 = *std::min_element(first.begin(), first.end());
    parallel(T, 5 * G, [&](int job) {
        constexpr int W_ = 8;
        int f = job / G, i = job % G;
        std::vector<Fx*> h(m);
        for (int q = 0; q < m; q++) h[q] = P[q]->field(f)->at(i);
        Vec in((size_t)W_ * S);
        for (int l = l0; l <= k + 1; l += W_) {
            int len = std::min(W_, k + 2 - l);
            for (int p = 0; p < S; p++)
                for (int e = 0; e < len; e++) in[(size_t)e * S + p] = h[order[p]][l + e];
            for (int q = 0; q < m; q++) {
                if (l + len <= first[q]) continue;
                int d = used[q] ? depth[q] + 1 : S;
                for (int e = 0; e < len; e++) {
                    Fx x = dot(&in[(size_t)e * S], c[q].data(), d);
                    if (!used[q]) add(x, x, h[q][l + e]);
                    if (small(x))
                        x = Fx{};
                    else
                        low[job][q] = std::min(low[job][q], l + e);
                    h[q][l + e] = x;
                }
            }
        }
    });
    for (int q = 0; q < m; q++) {
        int o = k + 2;
        for (auto& x : low) o = std::min(o, x[q]);
        P[q]->first = o;
    }
    return S;
}

int main(int argc, char** argv) {
    if (argc < 3) {
        puts("ladder_newton IN OUT [hold=0|1] [threads=1] [steps=12]");
        return 2;
    }
    fault = getenv("LADDER_FAULT") ? atoi(getenv("LADDER_FAULT")) : 0;
    const double noise = getenv("LADDER_NOISE") ? atof(getenv("LADDER_NOISE")) : 0;
    bool H = argc > 3 && atoi(argv[3]);
    int T = argc > 4 ? atoi(argv[4]) : 1, steps = argc > 5 ? atoi(argv[5]) : 12, J;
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
        values(v, J, w, R1, R2);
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
        std::vector<Run*> P;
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
            P.push_back(&t);
        }
        int count = 0;
        double grown = 0;
        for (int k = 0; k <= J; k++) {
            parallel(T, m + 1, [&](int p) { linear(v, part[p], k, w, R1, R2); });
            double top = 0;
            for (Run* t : P)
                for (const Fx& x : t->y[k + 1]) top = std::max(top, fabs(dbl(x)));
            if (top > ldexp(1, 64 * IL - 24)) {
                printf("a part reaches %.1e in one row: too large for IL %d, GROW %d\n", top, IL, GROW);
                return 1;
            }
            if (k < J && top > ldexp(1, GROW)) {
                eliminate(P, k, o, T);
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
        printf(
            "it %d%s  |R| %.2e  step %.2e  center %.2e  d omega %.2e  %d eliminations over %.0f decades, %.1f s  "
            "A %.15f  omega %.15f\n",
            it, H ? " held" : "", res, big, c0, dbl(sw), count, grown, sec.count(), dbl(y[0][0]), dbl(w));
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
        // steps shrink quadratically: the next one is estimated from the last two
        if (big < 1e-18 || (it && lam == 1 && big < 1e-6 && big * (big / prev) * (big / prev) < 1e-20)) {
            rc = 0;
            break;
        }
        prev = big;
    }
    if (!rc) {  // small steps alone do not show that the equations hold
        Run v;
        v.init(J, false);
        v.y = y;
        v.z = z;
        std::vector<Vec> R1(J + 1), R2(J + 1);
        values(v, J, w, R1, R2);
        double res = 0;
        for (int k = 0; k <= J; k++)
            for (int j = 0; j < n; j++) {
                res = std::max(res, fabs(dbl(R1[k][j])) / (1 + 2 * k));
                if (!(H && k == J && j < 2)) res = std::max(res, fabs(dbl(R2[k][j])) / (1 + 2 * k));
            }
        printf("solved to |R| %.2e\n", res);
        rc = !(res < 1e-12);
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
