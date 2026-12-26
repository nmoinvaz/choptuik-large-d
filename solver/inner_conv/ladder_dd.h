// ladder_dd.h: ladder_newton_n.cpp's numbers as double-doubles (-DDDNUM): Fx is the pair h + l, and `dot` runs on two (NEON) or four (AVX2) lanes.
// A double-double has 106 bits whatever its size, so nothing overflows; what is lost is relative to the largest term of a sum.
#if defined(__aarch64__)
#include <arm_neon.h>
typedef float64x2_t V;
constexpr int VL = 2;
static inline V vfma(V a, V b, V c) { return vfmaq_f64(c, a, b); }              // a b + c
static inline V vmsub(V a, V b, V c) { return vnegq_f64(vfmsq_f64(c, a, b)); }  // a b - c
static inline V vset(double a) { return vdupq_n_f64(a); }
static inline V vmul(V a, V b) { return vmulq_f64(a, b); }
static inline V vadd(V a, V b) { return vaddq_f64(a, b); }
static inline V vsub(V a, V b) { return vsubq_f64(a, b); }
static inline void vout(double* p, V a) { vst1q_f64(p, a); }
// the numbers p[0 .. VL), or p[0], p[-1], ..., as their high and low parts
static inline void load(const double* p, V& h, V& l) {
    float64x2x2_t v = vld2q_f64(p);
    h = v.val[0], l = v.val[1];
}
static inline void loadr(const double* p, V& h, V& l) {
    float64x2x2_t v = vld2q_f64(p - 2);
    h = vextq_f64(v.val[0], v.val[0], 1), l = vextq_f64(v.val[1], v.val[1], 1);
}
#else
#include <immintrin.h>
typedef __m256d V;
constexpr int VL = 4;
static inline V vfma(V a, V b, V c) { return _mm256_fmadd_pd(a, b, c); }
static inline V vmsub(V a, V b, V c) { return _mm256_fmsub_pd(a, b, c); }
static inline V vset(double a) { return _mm256_set1_pd(a); }
static inline V vmul(V a, V b) { return _mm256_mul_pd(a, b); }
static inline V vadd(V a, V b) { return _mm256_add_pd(a, b); }
static inline V vsub(V a, V b) { return _mm256_sub_pd(a, b); }
static inline void vout(double* p, V a) { _mm256_storeu_pd(p, a); }
static inline void load(const double* p, V& h, V& l) {
    V a = _mm256_loadu_pd(p), b = _mm256_loadu_pd(p + 4);
    h = _mm256_permute4x64_pd(_mm256_unpacklo_pd(a, b), 0xd8), l = _mm256_permute4x64_pd(_mm256_unpackhi_pd(a, b), 0xd8);
}
static inline void loadr(const double* p, V& h, V& l) {
    load(p - 6, h, l);
    h = _mm256_permute4x64_pd(h, 0x1b), l = _mm256_permute4x64_pd(l, 0x1b);
}
#endif
struct Fx {
    double h, l;
};
constexpr int N = 4;  // 256 bits in the small systems solved with mpfr

static inline Fx two(double a, double b) {
    double s = a + b, t = s - a;
    return {s, (a - (s - t)) + (b - t)};
}
static inline Fx quick(double a, double b) {
    double s = a + b;
    return {s, b - (s - a)};
}
static inline void add(Fx& r, const Fx& a, const Fx& b) {
    Fx s = two(a.h, b.h), t = two(a.l, b.l);
    s = quick(s.h, s.l + t.h);
    r = quick(s.h, s.l + t.l);
}
static inline void neg(Fx& r, const Fx& a) { r = {-a.h, -a.l}; }
static inline void sub(Fx& r, const Fx& a, const Fx& b) { add(r, a, Fx{-b.h, -b.l}); }
static inline Fx mul(const Fx& a, const Fx& b) {
    double p = a.h * b.h, e = __builtin_fma(a.h, b.h, -p);
    return quick(p, __builtin_fma(a.h, b.l, __builtin_fma(a.l, b.h, e)));
}
static inline Fx muli(const Fx& a, long k) {
    double p = a.h * k;
    return quick(p, __builtin_fma(a.h, (double)k, -p) + a.l * k);
}
static inline Fx divi(const Fx& a, u64 m) {
    double d = (double)m, q = a.h / d, r = __builtin_fma(-q, d, a.h) + a.l;
    return quick(q, r / d);
}
// sum of x_l y_l over l < n, y going forward or back
static inline Fx dot(const Fx* x, const Fx* y, int n, int step = 1) {
    constexpr int U = 2;
    V s[U], e[U];
    for (int u = 0; u < U; u++) s[u] = e[u] = vset(0);
    int l = 0;
    auto term = [&](int u, V xh, V xl, V yh, V yl) {
        V p = vmul(xh, yh), pe = vfma(xl, yh, vfma(xh, yl, vmsub(xh, yh, p)));
        V t = vadd(s[u], p), b = vsub(t, s[u]);
        e[u] = vadd(e[u], vadd(vadd(vsub(s[u], vsub(t, b)), vsub(p, b)), pe));
        s[u] = t;
    };
    if (step == 1 || step == -1)
        for (; l + U * VL <= n; l += U * VL)
            for (int u = 0; u < U; u++) {
                V xh, xl, yh, yl;
                load(&x[l + u * VL].h, xh, xl);
                if (step == 1)
                    load(&y[l + u * VL].h, yh, yl);
                else
                    loadr(&y[-(l + u * VL)].h, yh, yl);
                term(u, xh, xl, yh, yl);
            }
    Fx r{};
    double a[VL], b[VL];
    for (int u = 0; u < U; u++) {
        vout(a, s[u]), vout(b, e[u]);
#ifdef MUTSUM
        for (int i = 0; i < VL; i++) b[i] = 0;
#endif
        for (int i = 0; i < VL; i++) add(r, r, two(a[i], b[i]));
    }
    for (; l < n; l++) add(r, r, mul(x[l], y[l * step]));
    return r;
}
// sum over l of x_l y_(k-l), l0 <= l <= k
static Fx conv(const Fx* x, const Fx* y, int k, int l0) {
    if (l0 > k) return Fx{};
    return dot(x + l0, y + (k - l0), k - l0 + 1, -1);
}

static Fx from(mpfr_t x) {
    mpfr_t t;
    mpfr_init2(t, mpfr_get_prec(x));
    Fx r;
    r.h = mpfr_get_d(x, MPFR_RNDN);
    mpfr_sub_d(t, x, r.h, MPFR_RNDN);
    r.l = mpfr_get_d(t, MPFR_RNDN);
    mpfr_clear(t);
    return r;
}
static void to(mpfr_t x, const Fx& a) {
    mpfr_set_d(x, a.h, MPFR_RNDN);
    mpfr_add_d(x, x, a.l, MPFR_RNDN);
}
static double dbl(const Fx& a) { return a.h; }
static Fx fromi(u64 k) { return {(double)k, 0}; }
static Fx fromd(double v) { return {v, 0}; }
static bool small(const Fx& a) { return std::fabs(a.h) < 0x1p-110; }
