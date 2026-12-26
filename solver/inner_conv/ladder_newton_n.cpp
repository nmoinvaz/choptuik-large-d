// ladder_newton_n.cpp: ladder_newton.cpp of wip/i1326-rule (f2ef77831) with the 1/n terms of conv_v.py, n = D - 2 (#1326).
//
// The equations are all of conv_v.py's, with e = 1/n and e1 = e/(1 - e), cut at the harmonics M (odd) and M + 1 (even) and at the power J with
// Y_(J+1) = 0.  The linear system, the elimination that keeps its growing parts bounded and the controls are ladder_newton.cpp's.  At finite n,
// E_k holds Z below power k only, Z_k comes from the first equation over 1 + e (1 + 2k), and Y_(k+1) from the second.  The elimination then also
// combines W, X, U, the last row of E's part below and the two running sums.  n = 0 stands for infinity.
//
//     ladder_newton_n IN OUT [n=0] [hold=0|1] [threads=1] [steps=12] [tol=1e-12] [f64=0|1]
// It ends with the first whole step below tol. Newton's error after a step s is about s^2, so tol = 1e-6 is enough for 1e-12.
// -DDDNUM takes double-doubles in place of the fixed point (ladder_dd.h).
// f64 = 1 (with -DDDNUM) takes the parts in float64 first, about 1/10 of the work.  Such steps stall where float64 has no digits left, so
// the steps after that take double-doubles, and only one of those can end the run.  It is for a step in D or in M.  A step in J or in a starts
// near the solution and gets slower.  Measured with 4 threads and tol = 1e-6, f64 = 0 and f64 = 1:
//     D 9.5 to 9, M 33, J 1800          211.7 s    96.8 s  -54 %    0.48 GB  0.63 GB
//     M 49 to 57, D 8.5, J 2800         740.1 s   471.0 s  -36 %    1.95 GB  2.91 GB
//     J 1250 to 1490, D 13, M 57        177.2 s   233.0 s  +31 %    1.05 GB  1.59 GB
// IN, OUT: "M J a", omega, then for each power j = 0..J the re and im of the K harmonics of Y_j and then of Z_j; Y_(0,1) is real (conv_v.py's
// state has it imaginary).  -DMUTATE flips one 1/n term.  LADDER_FAULT=1 puts an error into a product (conv_v.py must find it), LADDER_FAULT=2
// leaves omega's weights out of the elimination (exit 1), LADDER_FAULT=3 lets a step with float64 parts end the run (exit 1), LADDER_FAULT=4
// leaves one product out of the float64 parts, -DMUTNAN lets a double-double state that blew up pass.  Exit 1 without convergence, and then nothing is written.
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
typedef unsigned __int128 u128;
typedef __int128 i128;
typedef uint64_t u64;
#ifdef DDNUM
constexpr bool DD = true;
#include "ladder_dd.h"
#else
constexpr bool DD = false;
constexpr int N = FL + IL;
static_assert(GROW < 64 * FL - 64, "the parts may grow past the fraction words: take more FL or -DGROW=60");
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
#endif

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
#ifdef MUTATE
constexpr bool MUT = true;  // control: one 1/n term, -2 e (k - 1) Z_(k-1), with the wrong sign
#else
constexpr bool MUT = false;
#endif
bool FIN = false;  // 1/n terms on
int M, K, G, Ke;  // K odd harmonics, Ke even ones, G points on half a period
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

// the larger of the two; std::max(a, NaN) is a, so a state that blew up would count as solved
#ifdef MUTNAN
static double top_of(double a, double x) { return std::max(a, x); }
static bool finite_(double) { return true; }
#else
static double top_of(double a, double x) { return x > a || x != x ? x : a; }
static bool finite_(double x) { return std::isfinite(x); }
#endif

static void read(Fx& r, mpfr_t x) { r = from(x); }
namespace wide {
using ::dbl;
using ::dot;
using ::fromi;
using ::Fx;
using ::read;
using ::to;
constexpr int BLOCK = 0;
constexpr int TOP = DD ? 24 : GROW;  // the parts are combined when a row of theirs passes 2^TOP
static void block(Fx*, const Fx*, const Fx*, int, int) {}
template <int W>
static void combine(Fx*, const Fx*, const Fx*, int) {}
#include "ladder_core.h"
}  // namespace wide
using namespace wide;
#ifdef DDNUM
namespace narrow {
#include "ladder_f64.h"
#include "ladder_core.h"
static Vec cut(const wide::Vec& a) {
    Vec r(a.size());
    for (size_t i = 0; i < a.size(); i++) r[i] = a[i].h;
    return r;
}
static std::vector<Vec> cut(const std::vector<wide::Vec>& a) {
    std::vector<Vec> r;
    for (const wide::Vec& x : a) r.push_back(cut(x));
    return r;
}
// the same step with its parts in float64, about the values v cut to float64
static bool newton_step(wide::Run& v, std::vector<Run>& part, int J, int o, int T, const ::Fx& w, const std::vector<wide::Vec>& R1,
                        const std::vector<wide::Vec>& R2, wide::Step& d) {
    const std::pair<const wide::Vec*, Vec*> tables[] = {{&wide::co, &co},   {&wide::so, &so},   {&wide::ce, &ce}, {&wide::se, &se},
                                                        {&wide::to_, &to_}, {&wide::te_, &te_}, {&wide::iz, &iz}, {&wide::iee, &iee}};
    if (co.empty()) {
        for (auto [from, into] : tables) *into = cut(*from);
        half_a = wide::half_a.h, two_a = wide::two_a.h, inv_G = wide::inv_G.h, e_ = wide::e_.h, e1_ = wide::e1_.h, a_ = wide::a_.h;
    }
    Run about;
    for (int f = 0; f < 8; f++) about.field(f)->g = cut(v.field(f)->g), about.field(f)->S = v.field(f)->S;
    about.y = cut(v.y);
    about.z = cut(v.z);
    Step s;
    if (!newton_step(about, part, J, o, T, w.h, cut(R1), cut(R2), s)) return false;
    auto widen = [](const std::vector<Vec>& a, std::vector<wide::Vec>& r) {
        r.assign(a.size(), wide::Vec());
        for (size_t k = 0; k < a.size(); k++)
            for (double x : a[k]) r[k].push_back({x, 0});
    };
    widen(s.y, d.y);
    widen(s.z, d.z);
    d.dw = {s.dw, 0}, d.g[0] = {s.g[0], 0}, d.g[1] = {s.g[1], 0};
    d.count = s.count, d.grown = s.grown;
    return true;
}
}  // namespace narrow
#endif

int main(int argc, char** argv) {
    if (argc < 3) {
        puts("ladder_newton_n IN OUT [n=0] [hold=0|1] [threads=1] [steps=12] [tol=1e-12] [f64=0|1]");
        return 2;
    }
    fault = getenv("LADDER_FAULT") ? atoi(getenv("LADDER_FAULT")) : 0;
    const double noise = getenv("LADDER_NOISE") ? atof(getenv("LADDER_NOISE")) : 0;
    const char* ns = argc > 3 ? argv[3] : "0";
    bool H = argc > 4 && atoi(argv[4]);
    int T = argc > 5 ? atoi(argv[5]) : 1, steps = argc > 6 ? atoi(argv[6]) : 12, J;
    const double tol = argc > 7 ? atof(argv[7]) : 1e-12;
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
    FIN = atof(ns) != 0;
    if (FIN) {
        Num en, e1, v;
        if (mpfr_set_str(en.x, ns, 10, MPFR_RNDN)) {
            puts("bad n");
            return 2;
        }
        mpfr_ui_div(en.x, 1, en.x, MPFR_RNDN);
        e_ = from(en.x);
        mpfr_ui_sub(v.x, 1, en.x, MPFR_RNDN);
        mpfr_div(e1.x, en.x, v.x, MPFR_RNDN);
        e1_ = from(e1.x);
        mpfr_set_d(v.x, a, MPFR_RNDN);
        a_ = from(v.x);
        for (int k = 0; k <= J; k++) {
            mpfr_mul_ui(v.x, en.x, 1 + 2 * k, MPFR_RNDN);
            mpfr_add_ui(v.x, v.x, 1, MPFR_RNDN);
            mpfr_ui_div(v.x, 1, v.x, MPFR_RNDN);
            iz.push_back(from(v.x));
            mpfr_mul_ui(v.x, e1.x, 2 * (1 + k), MPFR_RNDN);
            mpfr_add_ui(v.x, v.x, 1, MPFR_RNDN);
            mpfr_ui_div(v.x, 1, v.x, MPFR_RNDN);
            iee.push_back(from(v.x));
        }
    }
    int rc = 1, o = H ? 2 : 0, m = n - o;
    std::vector<Run> part;  // part p starts from harmonic p + o; part 1 of a free solve is driven by omega
    bool quick = argc > 8 && atoi(argv[8]);
#ifdef DDNUM
    std::vector<narrow::Run> rough;
#else
    if (quick) {
        puts("float64 parts need -DDDNUM");
        return 2;
    }
#endif
    double moved = 0, earlier = 0, before = 0;  // the last two steps, and |R| before the last one
    for (int it = 0; it < steps; it++) {
        auto t0 = std::chrono::steady_clock::now();
        Run v;
        v.init(J, false);
        v.y = y;
        v.z = z;
        std::vector<Vec> R1(J + 1), R2(J + 1);
        values(v, J, w, R1, R2);
        double most = 0;
        for (Field* f : {&v.Y, &v.Z, &v.B, &v.E, &v.c, &v.W, &v.X, &v.U})
            for (const Fx& x : f->g) most = top_of(most, fabs(dbl(x)));
        if (!DD && most > ldexp(1, 64 * IL - 12)) {
            printf("the iterate's fields reach %.1e: too large for IL %d\n", most, IL);
            return 1;
        }
        double res = 0;
        for (int k = 0; k <= J; k++)
            for (int j = 0; j < n; j++) {
                res = top_of(res, top_of(fabs(dbl(R1[k][j])), fabs(dbl(R2[k][j]))) / (1 + 2 * k));
                for (Fx* r : {&R1[k][j], &R2[k][j]})
                    if (noise) {
                        Fx e = fromd(noise * (2 * drand48() - 1));
                        add(*r, *r, e);
                    }
            }
        Step d;
#ifdef DDNUM
        // float64 parts while they pay: near a solution, steps that no longer cut |R| or themselves by 10 hand over for good, as do half the steps
        if (quick && it && (2 * it >= steps || moved < 1e-9 || (res < 1e-3 && !(res < 0.1 * before)) || (moved < 1e-2 && it > 1 && !(moved < 0.1 * earlier))))
            quick = false, rough = std::vector<narrow::Run>();
        const bool cheap = quick;
        if (cheap) rough.resize(m + 1);
        if (!cheap) part.resize(m + 1);
        if (!(cheap ? narrow::newton_step(v, rough, J, o, T, w, R1, R2, d) : newton_step(v, part, J, o, T, w, R1, R2, d))) return 1;
#else
        const bool cheap = false;
        part.resize(m + 1);
        if (!newton_step(v, part, J, o, T, w, R1, R2, d)) return 1;
#endif
        const std::vector<Vec>&dy = d.y, &dz = d.z;
        const Fx& sw = d.dw;
        Fx x;
        double big = 0, c0 = 1e-300;
        for (int k = 0; k <= J; k++)
            for (int j = 0; j < n; j++) big = top_of(big, fabs(dbl(dy[k][j])));
        for (int j = 0; j < n; j++)
            c0 = top_of(c0, fabs(dbl(dy[0][j])));  // limits the step, with omega; the late powers follow the center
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
            "A %.15f  omega %.15f  fields to %.1e%s\n",
            it, H ? " held" : "", res, big, c0, dbl(sw), d.count, d.grown, sec.count(), dbl(y[0][0]), dbl(w), most, cheap ? "  float64 parts" : "");
        fflush(stdout);
        if (H) printf("g %.15e %.15e\n", dbl(d.g[0]), dbl(d.g[1]));
        earlier = moved;
        moved = lam == 1 ? top_of(big, fabs(dbl(sw))) : 1e300;
        before = res;
        if (!(big < 1e60)) break;
        // only a step that was taken counts: an estimate from the last two misses errors in rows of large gain
        if (moved < tol && (!cheap || fault == 3)) {
            rc = 0;
            break;
        }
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
                res = top_of(res, fabs(dbl(R1[k][j])) / (1 + 2 * k));
                if (!(H && k == J && j < 2)) res = top_of(res, fabs(dbl(R2[k][j])) / (1 + 2 * k));
            }
        printf("solved to |R| %.2e\n", res);
        rc = !(res < (DD ? 1e-12 : 1e-20) && finite_(dbl(w)));
    }
    if (rc) {
        puts("no convergence, nothing written");
        return rc;
    }
    FILE* fo = fopen(argv[2], "w");
    fprintf(fo, "%d %d %.17g\n", M, J, a);
    auto wr = [&](const Fx& r) {
        to(tmp.x, r);
        mpfr_fprintf(fo, "%.*Re\n", DD ? 35 : 19 * FL + 3, tmp.x);
    };
    wr(w);
    for (int k = 0; k <= J; k++) {
        for (Fx& r : y[k]) wr(r);
        for (Fx& r : z[k]) wr(r);
    }
    fclose(fo);
    return 0;
}
