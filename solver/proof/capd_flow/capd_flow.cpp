// capd_flow.cpp -- validated flows of the M-harmonic inner system with the CAPD library (Lohner-type doubleton sets,
// CAPD 6.1.0), for any odd M given at run time: a second integrator for the point certificate's path and for lemma
// 6b1(M)'s covering (proof/A_lemmas_M.md 6.2, #360). Nothing is shared with solver/proof/validated_int.py,
// certify_M2_lohner.py, lemma6_common.py, lemma6_usys_M.py or the covering scripts. #189's capd_m5.cpp is the M = 5
// code of record.
//
// Equations: proof/A_lemmas_M.md section 1, with z = xi^2, c = C - delta_nu0, s_mu = i mu w, Q = V + (1 + s) P,
// W = V + [c Q], E = [P P]/2, every product projected onto its result's harmonics. With tau = log u, u = 1/z:
//     dP/dtau = -W/2
//     dV/dtau = -(u (W + [c W]) + G)/2,   G = -(2 + s) Q - (1 + s) W + [[C E] P]
//     dc/dtau = -z [C E]/2
// since z d/dz = -d/dtau. Real state (dim 2 NC + 1): Re y_k, Im y_k at 2k, 2k + 1, with y = (P mu ascending, V mu
// ascending, c nu ascending), then w.
//
// Paths, one real time s per leg:
//     ray <ra> <rb> <tag>                 u = (ra + (rb - ra) s) e^{-i phi0}, s in [0, 1]
//     arc <rho> <s0> <s1> <tag1> ...      u = rho e^{-i phi0 (1 - s)}, s from s0, a stop at each s_k
//     real <ra> <rb> <tag>                a ray with phi0 = 0
// A number is a decimal or p/q. The first line of a path file is "phi <p> <q>": phi0 = p pi / q. A run
// resumed from a saved set chooses its first steps afresh: its enclosures differ from the uncut run's, and both are
// valid.
//
//   capd_flow <M> field <points.txt> [--prec=B] [--mutate=..]    the right-hand sides at points, for field_check.py
//   capd_flow <M> c0|c1 <start.txt> <path.txt> [--num=mp|double] [--prec=B] [--order=N] [--tol=x] [--save=PREFIX]
//             [--mutate=sign|eps:<x>] [--cols=m] [--cpu=<seconds>] [--reorg=off]
//             [--kv=K] [--kc=K] [--last=FILE]
// c0: doubleton set x + C r0 + B r. c1: the same with the derivative columns D (m of them) carried by the variational
// equation over the whole set. At every stop: STOP (steps, radii, CPU seconds), BOX (the hull, decimal, rounded
// outward) and for c1 JAC (the derivative columns). --save writes the exact set at every stop to PREFIX_<tag>.set, a
// start file, before it prints the stop; --last writes the latest one alone to FILE.
// --cpu ends the run at the first stop after that many CPU seconds (exit status 5). --reorg=off keeps CAPD from folding
// r into r0 (its FactorReorganization). --kv and --kc scale V and c inside the integrator by powers of two; inputs and
// outputs are unscaled. These choices change the radii only.
// Mutations: sign flips [[C E] P] in G, eps:<x> replaces the 2 in -(2 + s) Q by 2 + x.

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "capd/capdlib.h"
#include "capd/mpcapdlib.h"
#include "capd/dynsys/MpStepControl.h"
#include "capd/dynsys/OdeSolver.hpp"

using capd::MpFloat;
using capd::autodiff::Node;
using std::cerr;
using std::cout;
using std::endl;

// Free lists for the small blocks MPFR asks for: with the system allocator about a third of a run's time is malloc.
struct Block {
  Block* next;
};
static const size_t QUANTUM = 8, CLASSES = 32;  // a limb: a block allocated before main is reused at its own size
static Block* freeList[CLASSES + 1];
static size_t classOf(size_t n) { return (n + QUANTUM - 1) / QUANTUM; }
static void* poolAlloc(size_t n) {
  size_t c = classOf(n);
  if (c > CLASSES) return std::malloc(n);
  Block* b = freeList[c];
  if (b) {
    freeList[c] = b->next;
    return b;
  }
  return std::malloc(c * QUANTUM);
}
static void poolFree(void* p, size_t n) {
  size_t c = classOf(n);
  if (c > CLASSES) return std::free(p);
  Block* b = static_cast<Block*>(p);
  b->next = freeList[c];
  freeList[c] = b;
}
static void* poolRealloc(void* p, size_t a, size_t b) {
  void* q = poolAlloc(b);
  std::memcpy(q, p, a < b ? a : b);
  poolFree(p, a);
  return q;
}

static int M, NO, NE, NC, DIM;
static double KV = 1, KC = 1;                            // the integrator's state is (P, KV V, KC c, w), powers of two
static const int NPAR = 9;
// parameters: 0 cos phi0, 1 sin phi0, 2 phi0, 3 ra, 4 rb, 5 rho, 6 sign of [[C E] P], 7 the 2 of -(2 + s) Q, 8 1/rho

static void setM(int m) {
  M = m;
  NO = M + 1;
  NE = M + 2;
  NC = 2 * NO + NE;
  DIM = 2 * NC + 1;
}

struct Cx {
  Node re, im;
};
typedef std::vector<Cx> CV;
static Cx operator+(const Cx& a, const Cx& b) { return Cx{a.re + b.re, a.im + b.im}; }
static Cx operator*(const Cx& a, const Cx& b) { return Cx{a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re}; }
static Cx sc(const Cx& a, const Node& s) { return Cx{a.re * s, a.im * s}; }
static Cx sc(const Cx& a, double s) { return Cx{a.re * s, a.im * s}; }

static int harmO(int a) { return 2 * a - M; }            // odd mu
static int harmE(int b) { return 2 * b - (M + 1); }      // even nu

// sum of X_nu Y_kappa over nu + kappa = target, nu even in range; Y odd or even
static Cx conv(const CV& X, const CV& Y, bool yOdd, int target) {
  Cx acc;
  bool any = false;
  for (int b = 0; b < NE; ++b) {
    int k = target - harmE(b);
    int j = yOdd ? k + M : k + M + 1;                    // twice the index
    if (j < 0 || j > 2 * ((yOdd ? NO : NE) - 1)) continue;
    Cx t = X[b] * Y[j / 2];
    acc = any ? acc + t : t;
    any = true;
  }
  return acc;
}
static CV evenOdd(const CV& X, const CV& Y) {
  CV r(NO);
  for (int a = 0; a < NO; ++a) r[a] = conv(X, Y, true, harmO(a));
  return r;
}
static CV evenEven(const CV& X, const CV& Y) {
  CV r(NE);
  for (int b = 0; b < NE; ++b) r[b] = conv(X, Y, false, harmE(b));
  return r;
}
// [P P]_nu / 2, by pairs mu < mu' and the square of mu = nu / 2
static CV halfSquare(const CV& P) {
  CV r(NE);
  for (int b = 0; b < NE; ++b) {
    int nu = harmE(b);
    bool any = false;
    Cx acc;
    for (int a = 0; a < NO; ++a) {
      int mu = harmO(a), mv = nu - mu;
      if (mv < mu || mv > M) continue;
      const Cx& x = P[a];
      const Cx& y = P[(mv + M) / 2];
      Cx t = (mu == mv) ? Cx{(sqr(x.re) - sqr(x.im)) * 0.5, x.re * x.im} : x * y;
      acc = any ? acc + t : t;
      any = true;
    }
    r[b] = acc;
  }
  return r;
}

// the brackets of the equations at (P, V, c, w): W, W + [c W], G, [C E]
static void brackets(Node in[], Node params[], CV& W, CV& WcW, CV& G, CV& CE) {
  CV P(NO), V(NO), c(NE), Q(NO);
  for (int a = 0; a < NO; ++a) P[a] = Cx{in[2 * a], in[2 * a + 1]};
  for (int a = 0; a < NO; ++a) V[a] = sc(Cx{in[2 * (NO + a)], in[2 * (NO + a) + 1]}, 1 / KV);
  for (int b = 0; b < NE; ++b) c[b] = sc(Cx{in[2 * (2 * NO + b)], in[2 * (2 * NO + b) + 1]}, 1 / KC);
  Node w = in[2 * NC];
  std::vector<Node> mw(NO);
  for (int a = 0; a < NO; ++a) {
    mw[a] = w * double(harmO(a));
    // Q = V + P + i mu w P
    Q[a] = Cx{V[a].re + P[a].re - mw[a] * P[a].im, V[a].im + P[a].im + mw[a] * P[a].re};
  }
  W = evenOdd(c, Q);
  for (int a = 0; a < NO; ++a) W[a] = W[a] + V[a];
  WcW = evenOdd(c, W);
  for (int a = 0; a < NO; ++a) WcW[a] = WcW[a] + W[a];
  CV E = halfSquare(P);
  CE = evenEven(c, E);
  for (int b = 0; b < NE; ++b) CE[b] = CE[b] + E[b];     // C = 1 + c
  G = evenOdd(CE, P);
  for (int a = 0; a < NO; ++a) {
    // G = sgn [[C E] P] - (two Q + W) - i mu w (Q + W)
    Cx qw = Q[a] + W[a];
    Cx t = sc(G[a], params[6]);
    G[a] = Cx{t.re - params[7] * Q[a].re - W[a].re + mw[a] * qw.im,
              t.im - params[7] * Q[a].im - W[a].im - mw[a] * qw.re};
  }
}

// out = -1/2 (dtau W, dtau_u (W + [c W]) + dtau G, dtau_z [C E]); dtau, dtau_u = dtau u, dtau_z = dtau z
static void emit(const CV& W, const CV& WcW, const CV& G, const CV& CE, bool dtauReal, const Node& dtau, const Cx& dtu,
                 const Cx& dtz, Node out[]) {
  auto mul = [&](const Cx& x) {                          // dtau (real) x, or i dtau x
    return dtauReal ? Cx{x.re * dtau, x.im * dtau} : Cx{-(x.im * dtau), x.re * dtau};
  };
  auto put = [&](int k, const Cx& x, double kappa) {
    out[2 * k] = x.re * (-0.5 * kappa);
    out[2 * k + 1] = x.im * (-0.5 * kappa);
  };
  for (int a = 0; a < NO; ++a) put(a, mul(W[a]), 1);
  for (int a = 0; a < NO; ++a) put(NO + a, WcW[a] * dtu + mul(G[a]), KV);
  for (int b = 0; b < NE; ++b) put(2 * NO + b, CE[b] * dtz, KC);
  out[2 * NC] = Node(0.);
}

static void rayVF(Node s, Node in[], int, Node out[], int, Node p[], int) {
  CV W, WcW, G, CE;
  brackets(in, p, W, WcW, G, CE);
  Node dr = p[4] - p[3];
  Node r = p[3] + dr * s;
  Node dtau = dr / r;                                    // tau = log r - i phi0
  Node dz = dtau / r;
  emit(W, WcW, G, CE, true, dtau, Cx{dr * p[0], -(dr * p[1])}, Cx{dz * p[0], dz * p[1]}, out);
}

static void arcVF(Node s, Node in[], int, Node out[], int, Node p[], int) {
  CV W, WcW, G, CE;
  brackets(in, p, W, WcW, G, CE);
  Node th = p[2] * (1. - s);                             // tau = log rho - i th, dtau = i phi0 ds
  Node co = cos(th), si = sin(th);
  Node a = p[2] * p[5], b = p[2] * p[8];
  // i phi0 rho e^{-i th} and i phi0 e^{i th} / rho
  emit(W, WcW, G, CE, false, p[2], Cx{a * si, a * co}, Cx{-(b * si), b * co}, out);
}

// ---------------------------------------------------------------- interval types
struct DTypes {
  typedef capd::DInterval Itv;
  typedef capd::IVector Vec;
  typedef capd::IMatrix Mat;
  typedef capd::IMap Map;
  typedef capd::IOdeSolver Solver;
  typedef capd::C0Rect2Set C0;
  typedef capd::C1Rect2Set C1;
};
struct MpTypes {
  typedef capd::MpInterval Itv;
  typedef capd::MpIVector Vec;
  typedef capd::MpIMatrix Mat;
  typedef capd::MpIMap Map;
  typedef capd::dynsys::OdeSolver<capd::MpIMap, capd::dynsys::MpLastTermsStepControl> Solver;
  typedef capd::MpC0Rect2Set C0;
  typedef capd::MpC1Rect2Set C1;
};

static int BASE = 10;                                    // of the number strings of the start file ("base 8" line)
static MpFloat mpStr(const std::string& s, MpFloat::RoundingMode r, int base, int prec) {
  MpFloat x(0., r, prec);
  x.get(s, r, prec, base);
  return x;
}
template <class Itv> static Itv mk(const std::string& lo, const std::string& hi, int base);
template <> capd::MpInterval mk(const std::string& lo, const std::string& hi, int base) {
  int p = MpFloat::getDefaultPrecision();
  return capd::MpInterval(mpStr(lo, MpFloat::RoundDown, base, p), mpStr(hi, MpFloat::RoundUp, base, p));
}
template <> capd::DInterval mk(const std::string& lo, const std::string& hi, int base) {
  return capd::DInterval(toDouble(mpStr(lo, MpFloat::RoundDown, base, 256), MpFloat::RoundDown),
                         toDouble(mpStr(hi, MpFloat::RoundUp, base, 256), MpFloat::RoundUp));
}

// a number of a path file: a decimal or p/q
template <class Itv> static Itv num(const std::string& s) {
  auto k = s.find('/');
  if (k == std::string::npos) return mk<Itv>(s, s, 10);
  std::string p = s.substr(0, k), q = s.substr(k + 1);
  return mk<Itv>(p, p, 10) / mk<Itv>(q, q, 10);
}

static std::string trim(std::string s) {
  while (!s.empty() && s.back() == ' ') s.pop_back();
  return s;
}
static std::string strDec(const MpFloat& x, MpFloat::RoundingMode r) {
  std::ostringstream o;
  x.put(o, r, 0, 10, 50);
  return trim(o.str());
}
static std::string strOct(const MpFloat& x) {            // exact
  std::ostringstream o;
  x.put(o, MpFloat::RoundNearest, 0, 8, 0);
  return trim(o.str());
}
static MpFloat toMp(double v) { return MpFloat(v, MpFloat::RoundNearest, 64); }
static MpFloat toMp(const MpFloat& v) { return v; }
template <class Itv> static std::string dec2(const Itv& x) {
  return strDec(toMp(x.leftBound()), MpFloat::RoundDown) + " " + strDec(toMp(x.rightBound()), MpFloat::RoundUp);
}
template <class Itv> static std::string oct2(const Itv& x) {
  return strOct(toMp(x.leftBound())) + " " + strOct(toMp(x.rightBound()));
}

static double diam(const capd::DInterval& x) { return x.rightBound() - x.leftBound(); }
static double diam(const capd::MpInterval& x) {
  MpFloat d = x.rightBound() - x.leftBound();
  return toDouble(d, MpFloat::RoundUp);
}

static double leftDouble(const capd::DInterval& x) { return x.leftBound(); }
static double rightDouble(const capd::DInterval& x) { return x.rightBound(); }
static double leftDouble(const capd::MpInterval& x) { return toDouble(x.leftBound(), MpFloat::RoundDown); }
static double rightDouble(const capd::MpInterval& x) { return toDouble(x.rightBound(), MpFloat::RoundUp); }

static double cpu() { return double(std::clock()) / CLOCKS_PER_SEC; }

// ---------------------------------------------------------------- input
struct Start {
  std::map<std::string, std::vector<std::vector<std::string>>> t;   // key -> rows of tokens
  int base = 10, cols = 0;
  bool scaled = false;                                   // the state is already the integrator's: a saved set
};
static double scaleOf(int i) { return i < 2 * NO ? 1 : i < 4 * NO ? KV : i < 2 * NC ? KC : 1; }
static Start readStart(const std::string& fn) {
  std::ifstream f(fn);
  if (!f) { cerr << "cannot open " << fn << endl; std::exit(2); }
  Start st;
  std::string ln;
  while (std::getline(f, ln)) {
    if (ln.empty() || ln[0] == '#') continue;
    std::istringstream is(ln);
    std::string k, v;
    is >> k;
    std::vector<std::string> row;
    while (is >> v) row.push_back(v);
    if (k == "base") st.base = std::atoi(row[0].c_str());
    else if (k == "cols") st.cols = std::atoi(row[0].c_str());
    else if (k == "scales") {
      KV = std::atof(row[0].c_str());
      KC = std::atof(row[1].c_str());
      st.scaled = true;
    }
    else if (k == "dim") {
      if (std::atoi(row[0].c_str()) != DIM) {
        cerr << fn << ": dim " << row[0] << " is not " << DIM << endl;
        std::exit(2);
      }
    } else st.t[k].push_back(row);
  }
  if ((int)st.t["x"].size() != DIM) { cerr << fn << ": expected " << DIM << " x lines" << endl; std::exit(2); }
  return st;
}
template <class T> static typename T::Vec vecOf(Start& st, const char* key) {
  typename T::Vec v(DIM);
  for (auto& r : st.t[key]) v[std::atoi(r[0].c_str())] = mk<typename T::Itv>(r[1], r[2], st.base);
  if (!st.scaled && !std::strcmp(key, "x"))
    for (int i = 0; i < DIM; ++i) v[i] *= typename T::Itv(scaleOf(i));
  return v;
}
template <class T> static typename T::Mat matOf(Start& st, const char* key, bool identity) {
  typename T::Mat m(DIM, DIM);
  if (st.t[key].empty() && identity)
    for (int i = 0; i < DIM; ++i) m[i][i] = typename T::Itv(1.);
  for (auto& r : st.t[key])
    m[std::atoi(r[0].c_str())][std::atoi(r[1].c_str())] = mk<typename T::Itv>(r[2], r[3], st.base);
  if (!st.scaled)
    for (int i = 0; i < DIM; ++i)
      for (int j = 0; j < DIM; ++j) m[i][j] *= typename T::Itv(scaleOf(i));
  return m;
}

struct Leg {
  std::string kind, a, b;                                // ray: ra, rb; arc: rho, s0
  std::vector<std::string> stops, tags;
};
static std::vector<Leg> readPath(const std::string& fn, int& p, int& q) {
  std::ifstream f(fn);
  if (!f) { cerr << "cannot open " << fn << endl; std::exit(2); }
  std::vector<Leg> legs;
  std::string ln;
  p = q = 0;
  while (std::getline(f, ln)) {
    if (ln.empty() || ln[0] == '#') continue;
    std::istringstream is(ln);
    Leg L;
    std::string t, g;
    is >> L.kind;
    if (L.kind == "phi") { is >> p >> q; continue; }
    is >> L.a >> L.b;
    if (L.kind == "ray" || L.kind == "real") {
      L.stops.push_back("1");
      is >> g;
      L.tags.push_back(g);
    } else if (L.kind == "arc") {
      while (is >> t >> g) { L.stops.push_back(t); L.tags.push_back(g); }
    } else { cerr << "bad path line: " << ln << endl; std::exit(2); }
    legs.push_back(L);
  }
  if (q == 0) { cerr << fn << ": no phi line" << endl; std::exit(2); }
  return legs;
}

struct Opt {
  int prec = 160, order = 24, cols = 0;
  double tol = 0, cpu = 0;
  bool reorg = true;
  std::string num = "mp", save, last, sign = "1", two = "2";
};

template <class T> static void setParams(typename T::Map& f, const Leg& L, int p, int q, const Opt& o) {
  typedef typename T::Itv Itv;
  Itv phi = L.kind == "real" ? Itv(0.) : Itv::pi() * Itv(p) / Itv(q);
  Itv a = num<Itv>(L.a), b = num<Itv>(L.b);
  bool ray = L.kind != "arc";
  Itv par[NPAR] = {cos(phi), sin(phi), phi, ray ? a : Itv(1.), ray ? b : Itv(1.), ray ? Itv(1.) : a,
                   mk<Itv>(o.sign, o.sign, 10), mk<Itv>(o.two, o.two, 10), ray ? Itv(1.) : Itv(1.) / a};
  for (int i = 0; i < NPAR; ++i) f.setParameter(i, par[i]);
}

// ---------------------------------------------------------------- the sets
template <class Mat> static void saveMat(std::ofstream& f, const char* key, const Mat& m) {
  for (int i = 0; i < DIM; ++i)
    for (int j = 0; j < DIM; ++j)
      if (!(m[i][j].leftBound() == 0. && m[i][j].rightBound() == 0.))
        f << key << " " << i << " " << j << " " << oct2(m[i][j]) << "\n";
}
template <class Vec> static void saveVec(std::ofstream& f, const char* key, const Vec& v) {
  for (int i = 0; i < DIM; ++i) f << key << " " << i << " " << oct2(v[i]) << "\n";
}
template <class Set> static void save0(std::ofstream& f, const Set& s) {
  saveVec(f, "x", s.get_x());
  saveMat(f, "C", s.get_C());
  saveVec(f, "r0", s.get_r0());
  saveMat(f, "B", s.get_B());
  saveVec(f, "r", s.get_r());
}
// Powers of two moved from the columns of C into r0, so that |C r0| is about |r0|: CAPD folds r0 into a box when r
// grows past 20 r0, whatever the size of C.
template <class T> static void balance(typename T::Mat& C, typename T::Vec& r0) {
  for (int j = 0; j < DIM; ++j) {
    double a = 0;
    for (int i = 0; i < DIM; ++i) a = std::max({a, std::fabs(leftDouble(C[i][j])), std::fabs(rightDouble(C[i][j]))});
    if (a == 0 || !std::isfinite(a)) continue;
    typename T::Itv s(std::ldexp(1., std::ilogb(a)));
    for (int i = 0; i < DIM; ++i) C[i][j] = C[i][j] / s;
    r0[j] = r0[j] * s;
  }
}

template <class T> struct Handle0 {
  typedef typename T::C0 Set;
  static Set make(Start& st) {
    auto x = vecOf<T>(st, "x");
    auto C = matOf<T>(st, "C", false);
    auto r0 = vecOf<T>(st, "r0");
    if (st.t["B"].empty()) balance<T>(C, r0);
    if (st.t["B"].empty()) return Set(x, C, r0, typename T::Itv(0.));
    return Set(x, C, r0, matOf<T>(st, "B", true), vecOf<T>(st, "r"), typename T::Itv(0.));
  }
  static void save(std::ofstream& f, const Set& s, int) { save0(f, s); }
  static void jac(const Set&, const std::string&, int, double&) {}
};
template <class T> struct Handle1 {
  typedef typename T::C1 Set;
  static Set make(Start& st) {
    typedef typename Set::C0BaseSet S0;
    typedef typename Set::C1BaseSet S1;
    auto x = vecOf<T>(st, "x");
    auto C = matOf<T>(st, "C", false);
    auto r0 = vecOf<T>(st, "r0");
    if (st.t["B"].empty()) balance<T>(C, r0);
    auto D = matOf<T>(st, "D", true);
    typename T::Itv t0(0.);
    S0 s0 = st.t["B"].empty() ? S0(x, C, r0) : S0(x, C, r0, matOf<T>(st, "B", true), vecOf<T>(st, "r"));
    if (st.t["Bj"].empty()) return Set(s0, S1(D), t0);
    return Set(s0, S1(D, matOf<T>(st, "Cj", false), matOf<T>(st, "R0j", false), matOf<T>(st, "Bj", true),
                      matOf<T>(st, "Rj", false)), t0);
  }
  static void save(std::ofstream& f, const Set& s, int cols) {
    f << "cols " << cols << "\n";
    save0(f, s);
    saveMat(f, "D", s.get_D());
    saveMat(f, "Cj", s.get_Cjac());
    saveMat(f, "R0j", s.get_R0());
    saveMat(f, "Bj", s.get_Bjac());
    saveMat(f, "Rj", s.get_R());
  }
  static void jac(const Set& s, const std::string& tag, int cols, double& r) {
    typename T::Mat J = (typename T::Mat)s;
    r = 0;
    for (int i = 0; i < DIM; ++i)
      for (int j = 0; j < cols; ++j) r = std::max(r, diam(J[i][j]) / 2 / scaleOf(i));
    if (tag.empty()) return;
    for (int i = 0; i < DIM; ++i)
      for (int j = 0; j < cols; ++j) {
        typename T::Itv v = J[i][j] / typename T::Itv(scaleOf(i));
        cout << "JAC " << tag << " " << i << " " << j << " " << dec2(v) << "\n";
      }
  }
};

static const int progress = std::getenv("CAPD_FLOW_PROGRESS") ? std::atoi(std::getenv("CAPD_FLOW_PROGRESS")) : 0;

// one validated step of at most `rest`; a failed enclosure is tried again with a shorter one, as in CAPD's TimeMap
template <class T, class Set> static void moveSet(typename T::Solver& solver, Set& set, typename T::Itv rest) {
  while (true) {
    try {
      solver.setMaxStep(rest);
      solver(set);
      return;
    } catch (std::exception&) {
      rest = rest / typename T::Itv(1.5);
      solver.clearCoefficients();
      if (rest.leftBound() < 1e-7) throw;
    }
  }
}

template <class T, class H> static int run(Start& st, const std::vector<Leg>& legs, int p, int q, const Opt& o) {
  typedef typename T::Itv Itv;
  typedef typename T::Vec Vec;
  typename H::Set set = H::make(st);
  set.onoffReorganization(o.reorg);
  int cols = o.cols ? o.cols : (st.cols ? st.cols : DIM), total = 0;
  Vec r0in = set.get_r0();
  auto radius = [&](const Vec& v) {
    double r = 0;
    for (int i = 0; i < 2 * NC; ++i) r = std::max(r, diam(v[i]) / 2 / scaleOf(i));
    return r;
  };
  auto write = [&](const std::string& tag, const std::string& fn) {
    std::string part = fn + ".part";
    std::ofstream f(part);
    f << "# " << tag << "\ndim " << DIM << "\nbase 8\nscales " << KV << " " << KC << "\n";
    H::save(f, set, cols);
    f.close();
    if (!f || std::rename(part.c_str(), fn.c_str())) throw std::runtime_error("cannot write " + fn);
  };
  auto report = [&](const std::string& tag) {
    if (tag != "start" && !o.save.empty()) write(tag, o.save + "_" + tag + ".set");
    if (tag != "start" && !o.last.empty()) write(tag, o.last);
    Vec v = (Vec)set;
    double rj = 0, rr = 0;
    H::jac(set, "", cols, rj);
    for (int i = 0; i < DIM; ++i) rr = std::max(rr, diam(set.get_r()[i]) / 2);
    bool same = true;                                    // r0 unchanged: C r0 is still the start set's parameter part
    Vec r0 = set.get_r0();
    for (int i = 0; i < DIM; ++i)
      same = same && r0[i].leftBound() == r0in[i].leftBound() && r0[i].rightBound() == r0in[i].rightBound();
    cout << "STOP " << tag << " steps " << total << std::scientific << std::setprecision(3) << " maxrad " << radius(v)
         << " r " << rr << " jacrad " << rj << " r0kept " << same;
    cout << std::fixed << std::setprecision(1) << " cpu " << cpu() << endl;
    for (int i = 0; i < DIM; ++i) cout << "BOX " << tag << " " << i << " " << dec2(v[i] / Itv(scaleOf(i))) << "\n";
    H::jac(set, tag, cols, rj);
    cout.flush();
  };
  report("start");
  typename T::Map ray(rayVF, DIM, DIM, NPAR, 1), arc(arcVF, DIM, DIM, NPAR, 1);
  for (const Leg& L : legs) {
    typename T::Map& f = (L.kind == "arc") ? arc : ray;
    setParams<T>(f, L, p, q, o);
    Itv t0 = L.kind != "arc" ? Itv(0.) : num<Itv>(L.b);
    set.setCurrentTime(t0);
    typename T::Solver solver(f, o.order);
    if (o.tol > 0) { solver.setAbsoluteTolerance(o.tol); solver.setRelativeTolerance(o.tol); }
    bool fresh = true;
    Itv step(0.);                                        // the last step that no stop has cut
    for (size_t k = 0; k < L.stops.size(); ++k) {
      Itv S = num<Itv>(L.stops[k]);
      if (S.leftBound() > t0.rightBound()) {
        if (fresh) solver.getStepControl().init(solver, set.getCurrentTime(), set);
        fresh = false;
        while (set.getCurrentTime() < S) {
          Itv rest = S - set.getCurrentTime();
          bool cut = rest.rightBound() < 2 * step.leftBound();
          if (cut && rest.leftBound() > step.rightBound()) rest = Itv((rest / Itv(2.)).leftBound());
          moveSet<T>(solver, set, rest);
          if (!cut) step = solver.getStep();
          ++total;
          if (progress > 0 && total % progress == 0) {
            double rj;
            H::jac(set, "", cols, rj);
            cerr << "  step " << total << " s = " << toMp(set.getCurrentTime().leftBound()) << " maxrad "
                 << radius((Vec)set) << " jacrad " << rj << " cpu " << cpu() << endl;
          }
        }
        Itv end = set.getCurrentTime();
        if (end.leftBound() > S.leftBound() || end.rightBound() < S.rightBound())
          throw std::runtime_error("a stop time was missed");
        t0 = S;
        set.setCurrentTime(S);
      }
      report(L.tags[k]);
      if (o.cpu > 0 && cpu() > o.cpu) {
        cout << "CPU LIMIT after stop " << L.tags[k] << endl;
        return 5;
      }
    }
  }
  cout << "DONE steps " << total << " cpu " << std::fixed << std::setprecision(1) << cpu() << endl;
  return 0;
}

// points file: "phi p q", then per point "point ray <ra> <rb> <s>" or "point arc <rho> 0 <s>" and DIM lines "v i <x>"
static int fieldMode(const std::string& fn, const Opt& o) {
  typedef MpTypes T;
  std::ifstream f(fn);
  if (!f) { cerr << "cannot open " << fn << endl; return 2; }
  int p = 1, q = 1, np = 0;
  std::string k;
  T::Map ray(rayVF, DIM, DIM, NPAR, 1), arc(arcVF, DIM, DIM, NPAR, 1);
  while (f >> k) {
    if (k == "phi") { f >> p >> q; continue; }
    Leg L;
    std::string s;
    f >> L.kind >> L.a >> L.b >> s;
    T::Vec y(DIM);
    for (int i = 0; i < DIM; ++i) {
      std::string v, d;
      int j;
      f >> v >> j >> d;
      y[j] = mk<T::Itv>(d, d, 10) * T::Itv(scaleOf(j));
    }
    T::Map& g = (L.kind == "arc") ? arc : ray;
    setParams<T>(g, L, p, q, o);
    T::Vec r = g(mk<T::Itv>(s, s, 10), y);
    for (int i = 0; i < DIM; ++i) cout << "F " << np << " " << i << " " << dec2(r[i] / T::Itv(scaleOf(i))) << "\n";
    ++np;
  }
  return np > 0 ? 0 : 2;
}

int main(int argc, char* argv[]) {
  if (argc < 4) { cerr << "usage: see the head of capd_flow.cpp" << endl; return 2; }
  setM(std::atoi(argv[1]));
  if (M < 1 || M % 2 == 0) { cerr << "M must be odd" << endl; return 2; }
  std::string mode = argv[2];
  std::vector<std::string> files;
  Opt o;
  for (int i = 3; i < argc; ++i) {
    std::string a = argv[i];
    auto eq = a.find('=');
    std::string k = a.substr(0, eq), v = eq == std::string::npos ? "" : a.substr(eq + 1);
    if (a.rfind("--", 0) != 0) files.push_back(a);
    else if (k == "--num") o.num = v;
    else if (k == "--prec") o.prec = std::atoi(v.c_str());
    else if (k == "--order") o.order = std::atoi(v.c_str());
    else if (k == "--tol") o.tol = std::atof(v.c_str());
    else if (k == "--save") o.save = v;
    else if (k == "--last") o.last = v;
    else if (k == "--cols") o.cols = std::atoi(v.c_str());
    else if (k == "--cpu") o.cpu = std::atof(v.c_str());
    else if (k == "--kv") KV = std::atof(v.c_str());
    else if (k == "--kc") KC = std::atof(v.c_str());
    else if (k == "--reorg") o.reorg = v != "off";
    else if (k == "--mutate" && v == "sign") o.sign = "-1";
    else if (k == "--mutate" && v.rfind("eps:", 0) == 0) o.two = v.substr(4);
    else { cerr << "unknown option " << a << endl; return 2; }
  }
  mp_set_memory_functions(poolAlloc, poolRealloc, poolFree);
  int ex;
  if (std::frexp(KV, &ex) != 0.5 || std::frexp(KC, &ex) != 0.5) {
    cerr << "--kv and --kc must be powers of two" << endl;
    return 2;
  }
  MpFloat::setDefaultPrecision(o.prec);
  MpFloat::setDefaultRndMode(MpFloat::RoundNearest);
  try {
    if (mode == "field") return fieldMode(files.at(0), o);
    Start st = readStart(files.at(0));
    int p, q;
    std::vector<Leg> legs = readPath(files.at(1), p, q);
    cout << "capd_flow M " << M << " " << mode << " num " << o.num << " prec " << o.prec << " order " << o.order
         << " tol " << o.tol << " sign " << o.sign << " two " << o.two << endl;
    bool c0 = mode == "c0", dbl = o.num == "double";
    if (c0 || mode == "c1") {
      if (dbl)
        return c0 ? run<DTypes, Handle0<DTypes>>(st, legs, p, q, o) : run<DTypes, Handle1<DTypes>>(st, legs, p, q, o);
      return c0 ? run<MpTypes, Handle0<MpTypes>>(st, legs, p, q, o) : run<MpTypes, Handle1<MpTypes>>(st, legs, p, q, o);
    }
  } catch (std::exception& e) {
    cout << "FAILED: " << e.what() << endl;
    return 4;
  }
  cerr << "unknown mode " << mode << endl;
  return 2;
}
