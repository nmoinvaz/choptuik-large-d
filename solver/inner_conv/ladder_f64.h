// ladder_f64.h: float64 in place of ladder_dd.h's double-doubles, for the parts of ladder_newton_n.cpp's cheap steps (f64=1).
typedef double Fx;
static inline void add(Fx& r, const Fx& a, const Fx& b) { r = a + b; }
static inline void sub(Fx& r, const Fx& a, const Fx& b) { r = a - b; }
static inline Fx mul(const Fx& a, const Fx& b) { return a * b; }
static inline Fx muli(const Fx& a, long k) { return a * (double)k; }
static inline Fx divi(const Fx& a, u64 m) { return a / (double)m; }
#if defined(__aarch64__)
static inline V load1(const double* p) { return vld1q_f64(p); }
static inline V load1r(const double* p) {  // p[0], p[-1]
    V v = vld1q_f64(p - 1);
    return vextq_f64(v, v, 1);
}
#else
static inline V load1(const double* p) { return _mm256_loadu_pd(p); }
static inline V load1r(const double* p) { return _mm256_permute4x64_pd(_mm256_loadu_pd(p - 3), 0x1b); }
#endif
constexpr int BLOCK = 32;
constexpr int TOP = 10;  // at 24 the digits lost between two eliminations are missed
// out[r] += sum of t_l f_(k + r - l) over lo <= l < k, for r < BLOCK
static void block(Fx* out, const Fx* t, const Fx* f, int lo, int k) {
    constexpr int U = BLOCK / VL;
    V s[U];
    for (int u = 0; u < U; u++) s[u] = load1(out + u * VL);
    for (int l = lo; l < k; l++) {
        V x = vset(t[l]);
        const double* g = f + (k - l);
        for (int u = 0; u < U; u++) s[u] = vfma(x, load1(g + u * VL), s[u]);
    }
    for (int u = 0; u < U; u++) vout(out + u * VL, s[u]);
}
// out[e] = sum of c_p in[p][e] over p < n, for e < W
template <int W>
static void combine(Fx* out, const Fx* in, const Fx* c, int n) {
    constexpr int U = W / VL;
    V s[U];
    for (int u = 0; u < U; u++) s[u] = vset(0);
    for (int p = 0; p < n; p++) {
        V x = vset(c[p]);
        for (int u = 0; u < U; u++) s[u] = vfma(x, load1(in + p * W + u * VL), s[u]);
    }
    for (int u = 0; u < U; u++) vout(out + u * VL, s[u]);
}
// sum of x_l y_l over l < n, y going forward or back
static inline Fx dot(const Fx* x, const Fx* y, int n, int step = 1) {
    constexpr int U = 8;
    V s[U];
    for (int u = 0; u < U; u++) s[u] = vset(0);
    int l = 0;
    if (step == 1)
        for (; l + U * VL <= n; l += U * VL)
            for (int u = 0; u < U; u++) s[u] = vfma(load1(x + l + u * VL), load1(y + l + u * VL), s[u]);
    else if (step == -1)
        for (; l + U * VL <= n; l += U * VL)
            for (int u = 0; u < U; u++) s[u] = vfma(load1(x + l + u * VL), load1r(y - (l + u * VL)), s[u]);
    for (int u = 1; u < U; u++) s[0] = vadd(s[0], s[u]);
    double a[VL], r = 0;
    vout(a, s[0]);
    for (int i = 0; i < VL; i++) r += a[i];
    for (; l < n; l++) r += x[l] * y[l * step];
    return r;
}
static Fx conv(const Fx* x, const Fx* y, int k, int l0) { return l0 > k ? 0 : dot(x + l0, y + (k - l0), k - l0 + 1, -1); }
static void read(Fx& r, mpfr_t x) { r = mpfr_get_d(x, MPFR_RNDN); }
static void to(mpfr_t x, const Fx& a) { mpfr_set_d(x, a, MPFR_RNDN); }
static double dbl(const Fx& a) { return a; }
static Fx fromi(u64 k) { return (double)k; }
static Fx fromd(double v) { return v; }
static bool small(const Fx& a) { return std::fabs(a) < 0x1p-110; }
