// ladder_newton_n.cpp: ladder_newton.cpp with the 1/n terms of conv_v.py, n = D - 2 (#1326).
//
// The equations are all of conv_v.py's, with e = 1/n and e1 = e/(1 - e), cut at the harmonics M (odd) and M + 1 (even) and at the power J with
// Y_(J+1) = 0. The recursion in the power still solves the linear system exactly: E_k holds Z below power k only, Z_k comes from the first equation
// over 1 + e (1 + 2k), and Y_(k+1) from the second. At n = 0, which stands for infinity, the arithmetic is ladder_newton.cpp's, digit for digit.
//
//     ladder_newton_n IN OUT [n=0] [hold=0|1] [threads=1] [steps=12]
// IN, OUT: "M J a", omega, then for each power j = 0..J the re and im of the K harmonics of Y_j and then of Z_j; Y_(0,1) is real (conv_v.py's
// state has it imaginary). Built with -DFL= -DIL= for more bits, -DMUTATE for the control. Exit 1 without convergence, exit 3 when a homogeneous part comes near the 64 IL bits.
#include <gmp.h>
#include <mpfr.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <thread>
#include <vector>

#ifndef FL
#define FL 8
#endif
#ifndef IL
#define IL 6
#endif
constexpr int N = FL + IL;
typedef unsigned __int128 u128;
typedef uint64_t u64;
struct Fx { u64 d[N]; };

static inline void add(Fx& r, const Fx& a, const Fx& b) { u128 c = 0; for (int i = 0; i < N; i++) { c += (u128)a.d[i] + b.d[i]; r.d[i] = (u64)c; c >>= 64; } }
static inline void neg(Fx& r, const Fx& a) { u128 c = 1; for (int i = 0; i < N; i++) { c += (u64)~a.d[i]; r.d[i] = (u64)c; c >>= 64; } }
static inline void sub(Fx& r, const Fx& a, const Fx& b) { u128 c = 1; for (int i = 0; i < N; i++) { c += (u128)a.d[i] + (u64)~b.d[i]; r.d[i] = (u64)c; c >>= 64; } }
static inline bool isneg(const Fx& a) { return a.d[N - 1] >> 63; }
struct Acc { u64 d[2 * N]; };

static inline void mac(Acc& s, const Fx& a, const Fx& b) {    // two's complement a * b added to s
    u64 p[2 * N] = {0};
    for (int i = 0; i < N; i++) { u64 c = 0; for (int j = 0; j < N; j++) { u128 t = (u128)a.d[i] * b.d[j] + p[i + j] + c; p[i + j] = (u64)t; c = (u64)(t >> 64); } p[i + N] = c; }
    if (isneg(a)) { u128 c = 1; for (int i = 0; i < N; i++) { c += (u128)p[i + N] + (u64)~b.d[i]; p[i + N] = (u64)c; c >>= 64; } }
    if (isneg(b)) { u128 c = 1; for (int i = 0; i < N; i++) { c += (u128)p[i + N] + (u64)~a.d[i]; p[i + N] = (u64)c; c >>= 64; } }
    u128 c = 0; for (int i = 0; i < 2 * N; i++) { c += (u128)s.d[i] + p[i]; s.d[i] = (u64)c; c >>= 64; }
}
static inline Fx take(const Acc& s) { Fx r; for (int i = 0; i < N; i++) r.d[i] = s.d[i + FL]; return r; }
static inline Fx mul(const Fx& a, const Fx& b) { Acc s; memset(&s, 0, sizeof s); mac(s, a, b); return take(s); }
static Fx muli(const Fx& a, long k) { Fx r; bool n = isneg(a); Fx b = a; if (n) neg(b, a); u128 c = 0; u64 m = k < 0 ? -k : k; for (int i = 0; i < N; i++) { c += (u128)b.d[i] * m; r.d[i] = (u64)c; c >>= 64; } if (n != (k < 0)) neg(r, r); return r; }
static Fx divi(const Fx& a, u64 m) { Fx b = a, r; bool n = isneg(a); if (n) neg(b, a); u128 c = 0; for (int i = N - 1; i >= 0; i--) { c = (c << 64) | b.d[i]; r.d[i] = (u64)(c / m); c %= m; } if (n) neg(r, r); return r; }
// sum over l of x_l y_(k-l), l0 <= l <= l1
static Fx conv(const Fx* x, const Fx* y, int k, int l0, int l1) { Acc s; memset(&s, 0, sizeof s); for (int l = l0; l <= l1; l++) mac(s, x[l], y[k - l]); return take(s); }

static Fx from(mpfr_t x) { mpz_t z; mpz_init(z); mpfr_t t; mpfr_init2(t, 64 * N + 64); mpfr_mul_2si(t, x, 64 * FL, MPFR_RNDN); mpfr_get_z(z, t, MPFR_RNDN); Fx r; memset(&r, 0, sizeof r); size_t c; bool n = mpz_sgn(z) < 0; mpz_abs(z, z); if (mpz_sizeinbase(z, 2) > 64 * N - 1) { puts("overflow"); exit(1); } mpz_export(r.d, &c, -1, 8, 0, 0, z); if (n) neg(r, r); mpz_clear(z); mpfr_clear(t); return r; }
static void to(mpfr_t x, const Fx& a) { Fx b = a; bool n = isneg(a); if (n) neg(b, a); mpz_t z; mpz_init(z); mpz_import(z, N, -1, 8, 0, 0, b.d); mpfr_set_z(x, z, MPFR_RNDN); mpfr_mul_2si(x, x, -64 * FL, MPFR_RNDN); if (n) mpfr_neg(x, x, MPFR_RNDN); mpz_clear(z); }
static double dbl(const Fx& a) { mpfr_t x; mpfr_init2(x, 64); to(x, a); double r = mpfr_get_d(x, MPFR_RNDN); mpfr_clear(x); return r; }
static Fx fromi(u64 k) { Fx r; memset(&r, 0, sizeof r); r.d[FL] = k; return r; }
static Fx fromd(double v) { mpfr_t x; mpfr_init2(x, 64); mpfr_set_d(x, v, MPFR_RNDN); Fx r = from(x); mpfr_clear(x); return r; }

int M, K, G, Ke;                                                // K odd harmonics, Ke even ones, G points on half a period
std::vector<Fx> co, so, ce, se;                                 // cos, sin (mu theta_i), odd and even mu; [mu * G + i]
Fx half_a, two_a, inv_G;
#ifdef MUTATE
constexpr bool MUT = true;                                    // control: one 1/n term, -2 e (k - 1) Z_(k-1), with the wrong sign
#else
constexpr bool MUT = false;
#endif
bool FIN = false;                                               // 1/n terms on
Fx e_, e1_, a_; std::vector<Fx> iz, iee;                       // 1/(1 + e (1 + 2k)), 1/(1 + 2 e1 (1 + k))

struct Field { std::vector<Fx> g; int S = 0; void init(int J) { S = J + 3; g.assign((size_t)G * S, Fx{}); } Fx* at(int i) { return &g[(size_t)i * S]; } const Fx* at(int i) const { return &g[(size_t)i * S]; } };
typedef std::vector<Fx> Vec;
struct Run {
    Field Y, Z, B, E, c, W, X, U; std::vector<Vec> y, z, Eh; Vec cumE, cumZZ;          // U = u E, X = Q/2 - E, W the right side of the first equation
    void init(int J) { for (Field* f : {&Y, &Z, &B, &E, &c}) f->init(J); if (FIN) { for (Field* f : {&W, &X, &U}) f->init(J); Eh.assign(J + 3, Vec(2 * Ke, Fx{})); cumE.assign(2 * Ke, Fx{}); cumZZ = cumE; } y.assign(J + 3, Vec(2 * K, Fx{})); z = y; }
    Field& rhs() { return FIN ? W : Z; }
};

static void project(const Vec& f, Vec& h, bool odd) {
    int m = odd ? K : Ke; const Fx *C = odd ? co.data() : ce.data(), *S = odd ? so.data() : se.data(); h.resize(2 * m);
    for (int k = 0; k < m; k++) { Acc p, q; memset(&p, 0, sizeof p); memset(&q, 0, sizeof q); for (int i = 0; i < G; i++) { mac(p, f[i], C[k * G + i]); mac(q, f[i], S[k * G + i]); } h[2 * k] = mul(take(p), inv_G); neg(h[2 * k + 1], mul(take(q), inv_G)); }
}
static void grid(const Vec& h, Vec& f, bool odd) {   // 2 Re sum h_mu e^(i mu theta), the mean once
    int m = odd ? K : Ke; const Fx *C = odd ? co.data() : ce.data(), *S = odd ? so.data() : se.data(); f.resize(G);
    for (int i = 0; i < G; i++) {
        Acc p; memset(&p, 0, sizeof p); Fx t;
        for (int k = odd ? 0 : 1; k < m; k++) { mac(p, h[2 * k], C[k * G + i]); neg(t, S[k * G + i]); mac(p, h[2 * k + 1], t); }
        f[i] = take(p); add(f[i], f[i], f[i]); if (!odd) add(f[i], f[i], h[0]);
    }
}
static void put(Field& F, int k, const Vec& f) { for (int i = 0; i < G; i++) F.at(i)[k] = f[i]; }

// (s + 2k + i mu w) a_k - 2 (k - 1) a_(k-1), and i mu b_k more when b is given
static Vec lhs(const std::vector<Vec>& a, int k, int s, const Fx& w, const std::vector<Vec>* b) {
    Vec q(2 * K); Fx p;
    for (int j = 0; j < K; j++) {
        int mu = 2 * j + 1; Fx re = muli(a[k][2 * j], s + 2 * k), im = muli(a[k][2 * j + 1], s + 2 * k);
        p = muli(mul(w, a[k][2 * j + 1]), mu); sub(re, re, p); p = muli(mul(w, a[k][2 * j]), mu); add(im, im, p);
        if (b) { p = muli((*b)[k][2 * j + 1], mu); sub(re, re, p); p = muli((*b)[k][2 * j], mu); add(im, im, p); }
        if (k) { p = muli(a[k - 1][2 * j], 2 * (k - 1)); sub(re, re, p); p = muli(a[k - 1][2 * j + 1], 2 * (k - 1)); sub(im, im, p); }
        q[2 * j] = re; q[2 * j + 1] = im;
    }
    return q;
}
static Vec product(const Field& a, const Field& b, const Field* da, const Field* db, int k, int l0, bool odd);
// row k of E and row k + 1 of c, or of their tangents r about the values v
static void metric(int k, Run& v, Run* t) {
    Run& r = t ? *t : v; Vec f(G), h; Fx x, p;
    for (int i = 0; i < G; i++) f[i] = t ? conv(v.Y.at(i), t->Y.at(i), k, 0, k) : divi(conv(v.Y.at(i), v.Y.at(i), k, 0, k), 2);
    project(f, h, false);
    if (FIN) {
        for (int j = 0; j < 2 * Ke; j++) { x = divi(mul(e_, r.cumZZ[j]), t ? 1 : 2); add(h[j], h[j], x); }      // cumZZ holds u Z Z, or u Z dZ
        Vec q = h;
        if (k) {
            Vec g = t ? product(v.U, v.X, &t->U, &t->X, k, 1, false) : product(v.U, v.X, nullptr, nullptr, k, 1, false);
            for (int j = 0; j < 2 * Ke; j++) { x = mul(e1_, g[j]); add(h[j], h[j], x); x = muli(mul(e1_, r.Eh[k - 1][j]), 2 * (k - 1)); add(h[j], h[j], x); }
        }
        for (int j = 0; j < 2 * Ke; j++) { h[j] = mul(iee[k], h[j]); sub(q[j], q[j], h[j]); add(r.cumE[j], r.cumE[j], h[j]); }
        r.Eh[k] = h; grid(q, f, false); put(r.X, k, f); Vec u(2 * Ke); for (int j = 0; j < 2 * Ke; j++) u[j] = mul(a_, r.cumE[j]); grid(u, f, false); put(r.U, k + 1, f);
    }
    grid(h, f, false); put(r.E, k, f);
    for (int i = 0; i < G; i++) { f[i] = conv(v.c.at(i), r.E.at(i), k, 0, k); if (t) { x = conv(t->c.at(i), v.E.at(i), k, 0, k); add(f[i], f[i], x); } }
    project(f, h, false); grid(h, f, false);
    for (int i = 0; i < G; i++) { Fx* c = r.c.at(i); x = mul(half_a, f[i]); p = muli(c[k], 2 * k); add(x, x, p); if (k) { p = muli(c[k - 1], k - 1); sub(x, x, p); } c[k + 1] = divi(x, k + 1); }
}
// add u Z_k Z (of the values v, or u Z dZ of the tangent t) to the running sum, which E at the powers above k reads
static void zz(int k, Run& v, Run* t) {
    Run& r = t ? *t : v; Vec f(G), h; for (int i = 0; i < G; i++) f[i] = t ? conv(v.Z.at(i), t->Z.at(i), k, 0, k) : conv(v.Z.at(i), v.Z.at(i), k, 0, k);
    project(f, h, false); for (int j = 0; j < 2 * Ke; j++) { Fx x = mul(a_, h[j]); add(r.cumZZ[j], r.cumZZ[j], x); }
}
// e [u E Z (l >= 1) - 2 (k - 1) Z_(k-1)], the part of W_k below Z_k (1 + e (1 + 2k)); for a tangent, about the values v
static Vec below(int k, Run& v, Run* t) {
    Run& r = t ? *t : v; Vec g(2 * K, Fx{}); if (!k) return g;
    g = t ? product(v.U, v.Z, &t->U, &t->Z, k, 1, true) : product(v.U, v.Z, nullptr, nullptr, k, 1, true);
    for (int j = 0; j < 2 * K; j++) { Fx p = muli(r.z[k - 1][j], 2 * (k - 1)); if (MUT) add(g[j], g[j], p); else sub(g[j], g[j], p); g[j] = mul(e_, g[j]); }
    return g;
}
static Vec product(const Field& a, const Field& b, const Field* da, const Field* db, int k, int l0, bool odd) {   // P of the sum over l >= l0 of a_l db_(k-l) + da_l b_(k-l)
    Vec f(G), h; Fx x; for (int i = 0; i < G; i++) { f[i] = db ? conv(a.at(i), db->at(i), k, l0, k) : conv(a.at(i), b.at(i), k, l0, k); if (da) { x = conv(da->at(i), b.at(i), k, l0, k); add(f[i], f[i], x); } }
    project(f, h, odd); return h;
}
static void values(Run& v, int J, const Fx& w, std::vector<Vec>& R1, std::vector<Vec>& R2) {      // all products of the iterate, and the residuals
    Vec f; for (int i = 0; i < G; i++) v.c.at(i)[0] = fromi(1);
    for (int k = 0; k <= J; k++) { grid(v.y[k], f, true); put(v.Y, k, f); grid(v.z[k], f, true); put(v.Z, k, f); }
    for (int k = 0; k <= J; k++) { metric(k, v, nullptr); if (FIN) zz(k, v, nullptr); }
    if (FIN) for (int k = 0; k <= J; k++) { Vec g = below(k, v, nullptr); Fx x; for (int j = 0; j < 2 * K; j++) { x = muli(mul(e_, v.z[k][j]), 1 + 2 * k); add(g[j], g[j], x); add(g[j], g[j], v.z[k][j]); } grid(g, f, true); put(v.W, k, f); }
    for (int k = 0; k <= J; k++) {
        Vec b = product(v.E, v.Y, nullptr, nullptr, k, 0, true); Fx x, p;
        for (int j = 0; j < 2 * K; j++) { x = muli(v.y[k + 1][j], k + 1); p = muli(v.y[k][j], 2 * k); sub(x, x, p); if (k) { p = muli(v.y[k - 1][j], k - 1); add(x, x, p); } x = mul(two_a, x); add(b[j], b[j], x); }
        grid(b, f, true); put(v.B, k, f);
        R1[k] = lhs(v.y, k, 1, w, nullptr); R2[k] = lhs(v.z, k, 2, w, nullptr); Vec h1 = product(v.c, v.rhs(), nullptr, nullptr, k, 0, true), h2 = product(v.c, v.B, nullptr, nullptr, k, 0, true);
        for (int j = 0; j < 2 * K; j++) { sub(R1[k][j], R1[k][j], h1[j]); sub(R2[k][j], R2[k][j], h2[j]); }
    }
}
// a solution t of the linearized equations about v from its y[0]; dw: with d omega = 1; R1, R2: driven by the residuals
static void linear(Run& v, Run& t, int J, const Fx& w, bool dw, const std::vector<Vec>* R1, const std::vector<Vec>* R2) {
    Vec f; Fx x, p; grid(t.y[0], f, true); put(t.Y, 0, f);
    for (int k = 0; k <= J; k++) {
        metric(k, v, &t);
        Vec g;
        if (FIN) { g = below(k, v, &t); grid(g, f, true); put(t.W, k, f); }
        Vec q = lhs(t.y, k, 1, w, dw ? &v.y : nullptr), h = product(v.c, v.rhs(), &t.c, &t.rhs(), k, 0, true);   // t.Z_k is still 0 here, so c_0 dZ_k stays out
        for (int j = 0; j < 2 * K; j++) { sub(q[j], q[j], h[j]); if (R1) add(q[j], q[j], (*R1)[k][j]); }
        if (FIN) { grid(q, f, true); for (int i = 0; i < G; i++) add(t.W.at(i)[k], t.W.at(i)[k], f[i]); }         // q is dW_k beyond the part already there
        t.z[k] = q; if (FIN) for (int j = 0; j < 2 * K; j++) t.z[k][j] = mul(iz[k], q[j]);
        grid(t.z[k], f, true); put(t.Z, k, f); if (FIN) zz(k, v, &t);
        q = lhs(t.z, k, 2, w, dw ? &v.z : nullptr); h = product(v.c, v.B, &t.c, &t.B, k, 0, true);
        for (int j = 0; j < 2 * K; j++) { sub(q[j], q[j], h[j]); if (R2) add(q[j], q[j], (*R2)[k][j]); }
        grid(q, f, true); put(t.B, k, f); h = product(v.E, v.Y, &t.E, &t.Y, k, 0, true);
        for (int j = 0; j < 2 * K; j++) { sub(x, q[j], h[j]); x = mul(half_a, x); p = muli(t.y[k][j], 2 * k); add(x, x, p); if (k) { p = muli(t.y[k - 1][j], k - 1); sub(x, x, p); } t.y[k + 1][j] = divi(x, k + 1); }
        grid(t.y[k + 1], f, true); put(t.Y, k + 1, f);
    }
}

struct Num { mpfr_t x; Num() { mpfr_init2(x, 64 * N); mpfr_set_zero(x, 1); } Num(const Num& o) { mpfr_init2(x, 64 * N); mpfr_set(x, o.x, MPFR_RNDN); } Num& operator=(const Num& o) { mpfr_set(x, o.x, MPFR_RNDN); return *this; } ~Num() { mpfr_clear(x); } };

int main(int argc, char** argv) {
    if (argc < 3) { puts("ladder_newton_n IN OUT [n=0] [hold=0|1] [threads=1] [steps=12]"); return 2; }
    const char* ns = argc > 3 ? argv[3] : "0"; bool H = argc > 4 && atoi(argv[4]); int T = argc > 5 ? atoi(argv[5]) : 1, steps = argc > 6 ? atoi(argv[6]) : 12, J; double a;
    FILE* fp = fopen(argv[1], "r"); static char buf[4096]; if (!fp || fscanf(fp, "%d %d %lf", &M, &J, &a) != 3) { puts("no input"); return 2; }
    K = (M + 1) / 2; Ke = K + 1; G = (3 * M + 5) / 2; int n = 2 * K; Num tmp; auto rd = [&](Fx& r) { if (fscanf(fp, "%4000s", buf) != 1) { puts("short input"); exit(2); } mpfr_set_str(tmp.x, buf, 10, MPFR_RNDN); r = from(tmp.x); };
    Fx w; rd(w); std::vector<Vec> y(J + 3, Vec(n, Fx{})), z = y; for (int k = 0; k <= J; k++) { for (Fx& x : y[k]) rd(x); for (Fx& x : z[k]) rd(x); } fclose(fp);
    mpfr_set_d(tmp.x, a, MPFR_RNDN); mpfr_div_ui(tmp.x, tmp.x, 2, MPFR_RNDN); half_a = from(tmp.x); mpfr_ui_div(tmp.x, 1, tmp.x, MPFR_RNDN); two_a = from(tmp.x);
    { mpfr_t p, q, s, c; mpfr_inits2(64 * N + 64, p, q, s, c, (mpfr_ptr)0); mpfr_const_pi(p, MPFR_RNDN); mpfr_set_ui(q, 1, MPFR_RNDN); mpfr_div_ui(q, q, G, MPFR_RNDN); inv_G = from(q);
      auto fill = [&](Vec& C, Vec& S, int m, int m0) { C.resize(m * G); S.resize(m * G); for (int k = 0; k < m; k++) for (int i = 0; i < G; i++) { mpfr_mul_ui(q, p, (unsigned long)(m0 + 2 * k) * i % (2 * G), MPFR_RNDN); mpfr_div_ui(q, q, G, MPFR_RNDN); mpfr_sin_cos(s, c, q, MPFR_RNDN); C[k * G + i] = from(c); S[k * G + i] = from(s); } };
      fill(co, so, K, 1); fill(ce, se, Ke, 0); mpfr_clears(p, q, s, c, (mpfr_ptr)0); }
    FIN = atof(ns) != 0;
    if (FIN) {
        Num en, e1, v; if (mpfr_set_str(en.x, ns, 10, MPFR_RNDN)) { puts("bad n"); return 2; }
        mpfr_ui_div(en.x, 1, en.x, MPFR_RNDN); e_ = from(en.x); mpfr_ui_sub(v.x, 1, en.x, MPFR_RNDN); mpfr_div(e1.x, en.x, v.x, MPFR_RNDN); e1_ = from(e1.x); mpfr_set_d(v.x, a, MPFR_RNDN); a_ = from(v.x);
        for (int k = 0; k <= J; k++) { mpfr_mul_ui(v.x, en.x, 1 + 2 * k, MPFR_RNDN); mpfr_add_ui(v.x, v.x, 1, MPFR_RNDN); mpfr_ui_div(v.x, 1, v.x, MPFR_RNDN); iz.push_back(from(v.x));
            mpfr_mul_ui(v.x, e1.x, 2 * (1 + k), MPFR_RNDN); mpfr_add_ui(v.x, v.x, 1, MPFR_RNDN); mpfr_ui_div(v.x, 1, v.x, MPFR_RNDN); iee.push_back(from(v.x)); }
    }
    double prev = 1e300; int rc = 1;
    for (int it = 0; it < steps; it++) {
        Run v; v.init(J); v.y = y; v.z = z; std::vector<Vec> R1(J + 1), R2(J + 1); values(v, J, w, R1, R2);
        double res = 0; for (int k = 0; k <= J; k++) for (int j = 0; j < n; j++) res = std::max(res, std::max(fabs(dbl(R1[k][j])), fabs(dbl(R2[k][j]))) / (1 + 2 * k));
        std::vector<std::vector<Vec>> ty(n + 1), tz(n + 1); Fx one = fromi(1);
        auto work = [&](int t0) { for (int p = t0; p <= n; p += T) { if (H && p < 2) continue; Run t; t.init(J); if (p < n && p != 1) t.y[0][p] = one; linear(v, t, J, w, p == 1, p == n ? &R1 : nullptr, p == n ? &R2 : nullptr); ty[p] = std::move(t.y); tz[p] = std::move(t.z); } };
        std::vector<std::thread> th; for (int t = 0; t < T; t++) th.emplace_back(work, t); for (auto& t : th) t.join();
        int o = H ? 2 : 0, m = n - o; std::vector<std::vector<Num>> A(m, std::vector<Num>(m + 1)); double grow = 0;
        for (int r = 0; r < m; r++) { for (int c = 0; c < m; c++) { to(A[r][c].x, ty[c + o][J + 1][r + o]); grow = std::max(grow, fabs(mpfr_get_d(A[r][c].x, MPFR_RNDN))); } to(A[r][m].x, ty[n][J + 1][r + o]); mpfr_neg(A[r][m].x, A[r][m].x, MPFR_RNDN); }
        if (!(grow < ldexp(1.0, 64 * IL - 24))) { printf("homogeneous part %.1e too near the %d integer bits\n", grow, 64 * IL); return 3; }
        Num q, s; for (int c = 0; c < m; c++) { int pv = c; for (int r = c; r < m; r++) if (mpfr_cmpabs(A[r][c].x, A[pv][c].x) > 0) pv = r; std::swap(A[c], A[pv]);
            for (int r = 0; r < m; r++) if (r != c) { mpfr_div(q.x, A[r][c].x, A[c][c].x, MPFR_RNDN); for (int k = c; k <= m; k++) { mpfr_mul(s.x, q.x, A[c][k].x, MPFR_RNDN); mpfr_sub(A[r][k].x, A[r][k].x, s.x, MPFR_RNDN); } } }
        std::vector<Vec> dy(J + 1), dz(J + 1); std::vector<Fx> al(n, Fx{}); for (int r = 0; r < m; r++) { mpfr_div(q.x, A[r][m].x, A[r][r].x, MPFR_RNDN); al[r + o] = from(q.x); }
        double big = 0; for (int k = 0; k <= J; k++) { dy[k] = ty[n][k]; dz[k] = tz[n][k]; for (int j = 0; j < n; j++) { Acc sy, sz; memset(&sy, 0, sizeof sy); memset(&sz, 0, sizeof sz); for (int p = o; p < n; p++) { mac(sy, al[p], ty[p][k][j]); mac(sz, al[p], tz[p][k][j]); } add(dy[k][j], dy[k][j], take(sy)); add(dz[k][j], dz[k][j], take(sz)); big = std::max(big, fabs(dbl(dy[k][j]))); } }
        double sw = dbl(al[1]); double lam = std::min(1.0, std::min(1.0 / big, 0.1 / (fabs(sw) + 1e-300))); Fx L = fromd(lam);
        for (int k = 0; k <= J; k++) for (int j = 0; j < n; j++) { Fx x = lam < 1 ? mul(L, dy[k][j]) : dy[k][j]; add(y[k][j], y[k][j], x); x = lam < 1 ? mul(L, dz[k][j]) : dz[k][j]; add(z[k][j], z[k][j], x); }
        Fx x = lam < 1 ? mul(L, al[1]) : al[1]; add(w, w, x);
        printf("it %d%s  |R| %.2e  step %.2e  d omega %.2e  grow %.1e  A %.15f  omega %.15f\n", it, H ? " held" : "", res, big, sw, grow, dbl(y[0][0]), dbl(w)); fflush(stdout);
        if (!(big < 1e60)) break; if (big < 1e-25 || (big < 1e-14 && prev < 1e-6)) { rc = 0; break; } prev = big;
    }
    FILE* fo = fopen(argv[2], "w"); fprintf(fo, "%d %d %.17g\n", M, J, a); auto wr = [&](const Fx& r) { to(tmp.x, r); mpfr_fprintf(fo, "%.40Re\n", tmp.x); };
    wr(w); for (int k = 0; k <= J; k++) { for (Fx& r : y[k]) wr(r); for (Fx& r : z[k]) wr(r); } fclose(fo); if (rc) puts("no convergence"); return rc;
}
