// ladder_core.h: ladder_newton_n.cpp's recursion, elimination and Newton step over the number type Fx of the namespace that includes it.
// With BLOCK > 0 the products take the tangents' rows in blocks: what the rows below a block add to its rows is summed once, in `gather`.
typedef std::vector<Fx> Vec;
Vec co, so, ce, se;  // cos and -sin of mu theta_i, odd and even mu; [mu * G + i]
Vec to_, te_;        // the same by point: [i * 2 m + 2 mu], [i * 2 m + 2 mu + 1], without the even mean
Fx half_a, two_a, inv_G;
Fx e_, e1_, a_;
std::vector<Fx> iz, iee;  // 1/(1 + e (1 + 2k)), 1/(1 + 2 e1 (1 + k))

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
    Field Y, Z, B, E, c, W, X, U;  // U = u E, X = Q/2 - E, W the right side of the first equation
    std::vector<Vec> y, z, Eh;
    Vec cumE, cumZZ;
    int first = 0;  // the rows below it are zero
    int base = 0;   // the products of the rows below it are in `pend`, for the rows base .. base + BLOCK - 1
    Vec pend;       // [(product * G + i) * BLOCK + row - base]
    int low() const { return std::max(first, base); }
    const Fx* late(int product, int k) const { return pend.empty() ? nullptr : &pend[(size_t)product * G * BLOCK + (k - base)]; }
    Fx dw{}, dr{};  // the weights of omega's column and of the residual that drive this part
    void init(int J, bool coefficients) {
        for (Field* f : {&Y, &Z, &B, &E, &c}) f->init(J);
        if (FIN) {
            for (Field* f : {&W, &X, &U}) f->init(J);
            Eh.assign(J + 3, Vec());
            cumE.assign(2 * Ke, Fx{});
            cumZZ = cumE;
        }
        y.assign(J + 3, coefficients ? Vec(2 * K, Fx{}) : Vec());
        z = y;
    }
    Field* field(int f) {
        Field* all[8] = {&Y, &Z, &B, &E, &c, &W, &X, &U};
        return all[f];
    }
    Field& rhs() { return FIN ? W : Z; }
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
// P of the sum of a_l b_(k-l), or of a_l db_(k-l) + da_l b_(k-l) for the tangents, which are zero below `first`
static Vec product(const Field& a, const Field& b, const Field* da, const Field* db, int k, int first, bool odd = true,
                   const Fx* late = nullptr) {
    Vec f(G), h;
    Fx x;
    for (int i = 0; i < G; i++) {
        f[i] = db ? conv(db->at(i), a.at(i), k, first) : conv(a.at(i), b.at(i), k, 0);
        if (da) {
            x = conv(da->at(i), b.at(i), k, first);
            add(f[i], f[i], x);
        }
        if (late) add(f[i], f[i], late[(size_t)i * BLOCK]);
    }
    project(f, h, odd);
    return h;
}
// row k of E = P(Y^2/2) and row k + 1 of c, or of their tangents r about the values v
static void metric(int k, Run& v, Run* t) {
    Run& r = t ? *t : v;
    Vec f(G), h;
    Fx x, p;
    for (int i = 0; i < G; i++)
        f[i] = t ? conv(t->Y.at(i), v.Y.at(i), k, t->low()) : divi(conv(v.Y.at(i), v.Y.at(i), k, 0), 2);
    if (const Fx* s = t ? t->late(0, k) : nullptr)
        for (int i = 0; i < G; i++) add(f[i], f[i], s[(size_t)i * BLOCK]);
    project(f, h, false);
    if (fault == 1 && !t && k == 3) {
        x = mul(h[2], fromd(1e-6));
        add(h[2], h[2], x);
    }
    if (FIN) {
        for (int j = 0; j < 2 * Ke; j++) {  // cumZZ holds u Z Z, or u Z dZ
            x = divi(mul(e_, r.cumZZ[j]), t ? 1 : 2);
            add(h[j], h[j], x);
        }
        Vec q = h;
        if (k) {
            Vec g = product(v.U, v.X, t ? &t->U : nullptr, t ? &t->X : nullptr, k, t ? t->low() : 0, false, t ? t->late(1, k) : nullptr);
            for (int j = 0; j < 2 * Ke; j++) {
                x = mul(e1_, g[j]);
                add(h[j], h[j], x);
                x = muli(mul(e1_, r.Eh[k - 1][j]), 2 * (k - 1));
                add(h[j], h[j], x);
            }
        }
        for (int j = 0; j < 2 * Ke; j++) {
            h[j] = mul(iee[k], h[j]);
            sub(q[j], q[j], h[j]);
            add(r.cumE[j], r.cumE[j], h[j]);
        }
        r.Eh[k] = h;
        if (k) Vec().swap(r.Eh[k - 1]);
        grid(q, f, false);
        put(r.X, k, f);
        Vec u(2 * Ke);
        for (int j = 0; j < 2 * Ke; j++) u[j] = mul(a_, r.cumE[j]);
        grid(u, f, false);
        put(r.U, k + 1, f);
    }
    grid(h, f, false);
    put(r.E, k, f);
    for (int i = 0; i < G; i++) {
        f[i] = conv(r.E.at(i), v.c.at(i), k, r.low());
        if (t) {
            x = conv(t->c.at(i), v.E.at(i), k, t->low());
            add(f[i], f[i], x);
        }
    }
    if (const Fx* s = t ? t->late(2, k) : nullptr)
        for (int i = 0; i < G; i++) add(f[i], f[i], s[(size_t)i * BLOCK]);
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
// add u Z_k Z (of the values v, or u Z dZ of the tangent t) to the running sum, which E at the powers above k reads
static void zz(int k, Run& v, Run* t) {
    Run& r = t ? *t : v;
    Vec f(G), h;
    for (int i = 0; i < G; i++) f[i] = t ? conv(t->Z.at(i), v.Z.at(i), k, t->low()) : conv(v.Z.at(i), v.Z.at(i), k, 0);
    if (const Fx* s = t ? t->late(3, k) : nullptr)
        for (int i = 0; i < G; i++) add(f[i], f[i], s[(size_t)i * BLOCK]);
    project(f, h, false);
    for (int j = 0; j < 2 * Ke; j++) {
        Fx x = mul(a_, h[j]);
        add(r.cumZZ[j], r.cumZZ[j], x);
    }
}
// e [u E Z (l >= 1) - 2 (k - 1) Z_(k-1)], the part of W_k below Z_k (1 + e (1 + 2k)); for a tangent, about the values v
static Vec below(int k, Run& v, Run* t) {
    Run& r = t ? *t : v;
    Vec g(2 * K, Fx{});
    if (!k) return g;
    g = product(v.U, v.Z, t ? &t->U : nullptr, t ? &t->Z : nullptr, k, t ? t->low() : 0, true, t ? t->late(4, k) : nullptr);
    for (int j = 0; j < 2 * K; j++) {
        Fx p = muli(r.z[k - 1][j], 2 * (k - 1));
        if (MUT)
            add(g[j], g[j], p);
        else
            sub(g[j], g[j], p);
        g[j] = mul(e_, g[j]);
    }
    return g;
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
    for (int k = 0; k <= J; k++) {
        metric(k, v, nullptr);
        if (FIN) zz(k, v, nullptr);
    }
    if (FIN)
        for (int k = 0; k <= J; k++) {
            Vec g = below(k, v, nullptr);
            Fx x;
            for (int j = 0; j < 2 * K; j++) {
                x = muli(mul(e_, v.z[k][j]), 1 + 2 * k);
                add(g[j], g[j], x);
                add(g[j], g[j], v.z[k][j]);
            }
            grid(g, f, true);
            put(v.W, k, f);
        }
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
        Vec h1 = product(v.c, v.rhs(), nullptr, nullptr, k, 0), h2 = product(v.c, v.B, nullptr, nullptr, k, 0);
        for (int j = 0; j < 2 * K; j++) {
            sub(R1[k][j], R1[k][j], h1[j]);
            sub(R2[k][j], R2[k][j], h2[j]);
        }
    }
}
// the part of the rows k .. k + BLOCK - 1 of all products that the rows of t below k make
static void gather(Run& v, Run& t, int k) {
    Field* by[8][4] = {{&t.Y, &v.Y},           {&t.U, &v.X, &t.X, &v.U},           {&t.E, &v.c, &t.c, &v.E}, {&t.Z, &v.Z}, {&t.U, &v.Z, &t.Z, &v.U},
                       {&t.c, &v.rhs(), &t.rhs(), &v.c}, {&t.c, &v.B, &t.B, &v.c}, {&t.E, &v.Y, &t.Y, &v.E}};
    t.base = k;
    t.pend.assign((size_t)8 * G * BLOCK, Fx{});
    Vec end(k + BLOCK);  // a factor whose rows end below k + BLOCK
    for (int i = 0; i < G; i++)
        for (int p = 0; p < 8; p++) {
            if ((!FIN && (p == 1 || p == 4)) || (fault == 4 && p == 6)) continue;
            for (int q = 0; q < 4 && by[p][q]; q += 2) {
                const Fx* f = by[p][q + 1]->at(i);
                if (int S = by[p][q + 1]->S; S < k + BLOCK) {
                    std::copy(f, f + S, end.begin());
                    f = end.data();
                }
                block(&t.pend[(size_t)(p * G + i) * BLOCK], by[p][q]->at(i), f, t.first, k);
            }
        }
}
// row k of a solution t of the linearized equations about v, and its Y_(k+1)
static void linear(Run& v, Run& t, int k, const Fx& w, const std::vector<Vec>& R1, const std::vector<Vec>& R2) {
    Vec f;
    Fx x, p;
    if constexpr (BLOCK > 0)
        if (k % BLOCK == 0) gather(v, t, k);
    metric(k, v, &t);
    if (FIN) {
        Vec g = below(k, v, &t);
        grid(g, f, true);
        put(t.W, k, f);
    }
    Vec q = lhs(t.y, k, 1, w, &v.y, &t.dw),
        h = product(v.c, v.rhs(), &t.c, &t.rhs(), k, t.low(), true, t.late(5, k));  // t.Z_k is still 0 here, so c_0 dZ_k stays out
    for (int j = 0; j < 2 * K; j++) {
        sub(q[j], q[j], h[j]);
        x = mul(t.dr, R1[k][j]);
        add(q[j], q[j], x);
    }
    if (FIN) {  // q is dW_k beyond the part already there
        grid(q, f, true);
        for (int i = 0; i < G; i++) add(t.W.at(i)[k], t.W.at(i)[k], f[i]);
        for (int j = 0; j < 2 * K; j++) q[j] = mul(iz[k], q[j]);
    }
    t.z[k] = q;
    grid(q, f, true);
    put(t.Z, k, f);
    if (FIN) zz(k, v, &t);
    q = lhs(t.z, k, 2, w, &v.z, &t.dw);
    h = product(v.c, v.B, &t.c, &t.B, k, t.low(), true, t.late(6, k));
    for (int j = 0; j < 2 * K; j++) {
        sub(q[j], q[j], h[j]);
        x = mul(t.dr, R2[k][j]);
        add(q[j], q[j], x);
    }
    grid(q, f, true);
    put(t.B, k, f);
    h = product(v.E, v.Y, &t.E, &t.Y, k, t.low(), true, t.late(7, k));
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
            read(c[q][i], C[order[i]][q].x);
            first[q] = std::min(first[q], P[order[i]]->first);
        }
        read(c[q][depth[q]], C[q][q].x);  // 1 for a part that is no pivot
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
    if (FIN)
        for (int j = 0; j < 2 * Ke; j++) {
            mix([&](int q) -> Fx& { return P[q]->Eh[k][j]; });
            mix([&](int q) -> Fx& { return P[q]->cumE[j]; });
            mix([&](int q) -> Fx& { return P[q]->cumZZ[j]; });
        }
    const int nf = FIN ? 8 : 5;
    std::vector<std::vector<int>> low(nf * G, std::vector<int>(m, k + 2));
    int l0 = *std::min_element(first.begin(), first.end());
    if constexpr (BLOCK > 0) {
        parallel(T, (nf + 8) * G, [&](int job) {
            constexpr int W_ = 16;
            const bool sums = job >= nf * G;
            std::vector<Fx*> h(m);
            for (int q = 0; q < m; q++) h[q] = sums ? &P[q]->pend[(size_t)(job - nf * G) * BLOCK] : P[q]->field(job / G)->at(job % G);
            const int end = sums ? BLOCK : k + 2;
            Vec in((size_t)W_ * S);
            Fx x[W_];
            for (int l = sums ? 0 : l0; l < end; l += W_) {
                int len = std::min(W_, end - l);
                for (int p = 0; p < S; p++)
                    for (int e = 0; e < W_; e++) in[(size_t)p * W_ + e] = e < len ? h[order[p]][l + e] : Fx{};
                for (int q = 0; q < m; q++) {
                    if (!sums && l + len <= first[q]) continue;
                    combine<W_>(x, in.data(), c[q].data(), used[q] ? depth[q] + 1 : S);
                    for (int e = 0; e < len; e++) {
                        if (!used[q]) add(x[e], x[e], h[q][l + e]);
                        if (small(x[e]))
                            x[e] = Fx{};
                        else if (!sums)
                            low[job][q] = std::min(low[job][q], l + e);
                        h[q][l + e] = x[e];
                    }
                }
            }
        });
    } else
    parallel(T, nf * G, [&](int job) {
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

// Newton's step about v: the parts that start from the harmonics o, o + 1, ... and the particular one, and their sum with Y_(J+1) = 0
struct Step {
    std::vector<Vec> y, z;
    Fx dw{}, g[2]{};  // of omega, and the two rows of Y_(J+1) that a held solve leaves
    int count = 0;    // eliminations, and the decades that they took out
    double grown = 0;
};
static bool newton_step(Run& v, std::vector<Run>& part, int J, int o, int T, const Fx& w, const std::vector<Vec>& R1, const std::vector<Vec>& R2, Step& d) {
    const int m = part.size() - 1, n = 2 * K;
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
    for (int k = 0; k <= J; k++) {
        parallel(T, m + 1, [&](int p) { linear(v, part[p], k, w, R1, R2); });
        double top = 0;
        for (Run* t : P)
            for (const Fx& x : t->y[k + 1]) top = top_of(top, fabs(dbl(x)));
        if (!DD && top > ldexp(1, 64 * IL - 24)) {
            printf("a part reaches %.1e in one row: too large for IL %d, GROW %d\n", top, IL, GROW);
            return false;
        }
        if (k < J && top > ldexp(1, TOP)) {
            eliminate(P, k, o, T);
            d.count++;
            d.grown += log10(top);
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
        read(al[r], q.x);
    }
    al[m] = fromi(1);
    d.y.assign(J + 1, Vec());
    d.z.assign(J + 1, Vec());
    parallel(T, 2 * (J + 1), [&](int job) {
        int k = job / 2;
        Vec f(G), x(m + 1);
        for (int i = 0; i < G; i++) {
            for (int p = 0; p <= m; p++) x[p] = (job % 2 ? part[p].Z : part[p].Y).at(i)[k];
            f[i] = dot(x.data(), al.data(), m + 1);
        }
        project(f, (job % 2 ? d.z : d.y)[k], true);
    });
    Fx x;
    for (int p = 0; p <= m; p++) {
        x = mul(al[p], part[p].dw);
        add(d.dw, d.dw, x);
    }
    if (o)
        for (int j = 0; j < 2; j++)
            for (int p = 0; p <= m; p++) {
                x = mul(al[p], part[p].y[J + 1][j]);
                add(d.g[j], d.g[j], x);
            }
    return true;
}
