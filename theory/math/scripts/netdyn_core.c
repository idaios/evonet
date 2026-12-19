/*
 * netdyn_core.c -- independent re-implementation of evonet's GRN development
 * (src/grn.c), written from the factorised ("channel") form of the dynamics:
 *
 *   v_k(s) = sum_{j: s_j = 1} sigma_j m_{jk}          (k = 1..B binding channels)
 *   h_i(s) = c_i * sum_k a_{ik} v_k(s)
 *   s_i'   = 1[h_i(s) > 0]
 *
 * with c_i = R1[i] bit 0, a_i = R1[i] bits 1..B, sigma_j = +1 if R2[j] bit 0 else -1,
 * m_j = R2[j] bits 1..B.  Attractors are found with a visited-stamp table (not
 * Brent), so the code path differs from the simulator; agreement is checked in
 * netdyn_check.py.
 *
 * Build: cc -O2 -shared -fPIC netdyn_core.c -o libnetdyn.so
 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define NMAX 16
#define BMAX 31

static uint32_t stamp_run = 0;
static uint32_t stamp[1u << NMAX];
static int stamp_t[1u << NMAX];
static uint32_t hist[(1u << NMAX) + 1];

typedef struct {
    int n, B;
    int c[NMAX];          /* 0/1 */
    int sig[NMAX];        /* +-1 */
    uint32_t a[NMAX];     /* binding bits of R1 (B bits) */
    uint32_t m[NMAX];     /* binding bits of R2 */
} net_t;

static void load(net_t *x, int n, int bits, const uint32_t *r1, const uint32_t *r2)
{
    x->n = n; x->B = bits - 1;
    for (int i = 0; i < n; ++i) {
        x->c[i] = r1[i] & 1u;
        x->a[i] = r1[i] >> 1;
        x->sig[i] = (r2[i] & 1u) ? 1 : -1;
        x->m[i] = r2[i] >> 1;
    }
}

static uint32_t step(const net_t *x, uint32_t s)
{
    int v[BMAX];
    for (int k = 0; k < x->B; ++k) v[k] = 0;
    for (int j = 0; j < x->n; ++j) {
        if (!((s >> j) & 1u)) continue;
        uint32_t mj = x->m[j];
        while (mj) {
            int k = __builtin_ctz(mj);
            v[k] += x->sig[j];
            mj &= mj - 1;
        }
    }
    uint32_t out = 0;
    for (int i = 0; i < x->n; ++i) {
        if (!x->c[i]) continue;
        int h = 0;
        uint32_t ai = x->a[i];
        while (ai) {
            int k = __builtin_ctz(ai);
            h += v[k];
            ai &= ai - 1;
        }
        if (h > 0) out |= 1u << i;
    }
    return out;
}

/* Develops; returns period, writes transient length, start index of the cycle in
 * hist (= transient), worst distance and representative (worst) state, the sum of
 * f(d) over the cycle and the cycle's minimum distance. */
static int develop(const net_t *x, uint32_t init, uint32_t target, uint32_t keymask,
                   int *trans, int *dworst, uint32_t *pheno, double s, double p,
                   double *sumfit, int *dbest)
{
    if (++stamp_run == 0) { memset(stamp, 0, sizeof stamp); stamp_run = 1; }
    uint32_t st = init;
    int t = 0;
    while (stamp[st] != stamp_run) {
        stamp[st] = stamp_run;
        stamp_t[st] = t;
        hist[t++] = st;
        st = step(x, st);
    }
    int t0 = stamp_t[st];
    int per = t - t0;
    int dw = -1, db = 1 << 30;
    uint32_t ph = 0;
    double sf = 0.0;
    for (int u = t0; u < t; ++u) {
        int d = __builtin_popcount((hist[u] ^ target) & keymask);
        if (d > dw) { dw = d; ph = hist[u]; }
        if (d < db) db = d;
        sf += exp(-pow((double)d, p) / s);
    }
    if (trans) *trans = t0;
    if (dworst) *dworst = dw;
    if (pheno) *pheno = ph;
    if (sumfit) *sumfit = sf;
    if (dbest) *dbest = db;
    return per;
}

/* Batch evaluation of G genotypes (r1, r2: G*n each). Any output pointer may be NULL. */
void nd_eval_batch(long G, int n, int bits, const uint32_t *r1, const uint32_t *r2,
                   uint32_t init, uint32_t target, uint32_t keymask, double s, double p,
                   int *period, int *dist, int *trans, uint32_t *pheno, double *meanfit,
                   int *dbest)
{
    net_t x;
    for (long g = 0; g < G; ++g) {
        load(&x, n, bits, r1 + g * n, r2 + g * n);
        int tr, dw, db; uint32_t ph; double sf;
        int per = develop(&x, init, target, keymask, &tr, &dw, &ph, s, p, &sf, &db);
        if (period) period[g] = per;
        if (dist) dist[g] = dw;
        if (trans) trans[g] = tr;
        if (pheno) pheno[g] = ph;
        if (meanfit) meanfit[g] = sf / per;
        if (dbest) dbest[g] = db;
    }
}

/* All 2*n*bits single-bit mutants of one genotype, site order
 * (gene i, region w in {0: R1, 1: R2}, bit b) -> index (i*2 + w)*bits + b. */
void nd_single_mutants(int n, int bits, const uint32_t *r1, const uint32_t *r2,
                       uint32_t init, uint32_t target, uint32_t keymask,
                       int *period, int *dist)
{
    uint32_t q1[NMAX], q2[NMAX];
    net_t x;
    for (int i = 0; i < n; ++i)
        for (int w = 0; w < 2; ++w)
            for (int b = 0; b < bits; ++b) {
                memcpy(q1, r1, n * sizeof *q1);
                memcpy(q2, r2, n * sizeof *q2);
                if (w == 0) q1[i] ^= 1u << b; else q2[i] ^= 1u << b;
                load(&x, n, bits, q1, q2);
                int dw;
                int per = develop(&x, init, target, keymask, NULL, &dw, NULL, 1.0, 1.0, NULL, NULL);
                int idx = (i * 2 + w) * bits + b;
                period[idx] = per;
                dist[idx] = dw;
            }
}

/* All double mutants (pairs of distinct sites x<y) of one genotype.
 * Output arrays have L*L entries (L = 2*n*bits), filled for x<y (and mirrored). */
void nd_double_mutants(int n, int bits, const uint32_t *r1, const uint32_t *r2,
                       uint32_t init, uint32_t target, uint32_t keymask,
                       int *period, int *dist)
{
    int L = 2 * n * bits;
    uint32_t q1[NMAX], q2[NMAX];
    net_t x;
    for (int u = 0; u < L; ++u)
        for (int v = u + 1; v < L; ++v) {
            memcpy(q1, r1, n * sizeof *q1);
            memcpy(q2, r2, n * sizeof *q2);
            int sites[2] = {u, v};
            for (int z = 0; z < 2; ++z) {
                int i = sites[z] / (2 * bits), w = (sites[z] / bits) % 2, b = sites[z] % bits;
                if (w == 0) q1[i] ^= 1u << b; else q2[i] ^= 1u << b;
            }
            load(&x, n, bits, q1, q2);
            int dw;
            int per = develop(&x, init, target, keymask, NULL, &dw, NULL, 1.0, 1.0, NULL, NULL);
            period[u * L + v] = period[v * L + u] = per;
            dist[u * L + v] = dist[v * L + u] = dw;
        }
}

/* Exhaustive enumeration: genotype index g has L = 2*n*bits bits; bits
 * [(i*2+w)*bits, (i*2+w+1)*bits) hold R1[i] (w=0) or R2[i] (w=1). */
void nd_enumerate(int n, int bits, uint32_t init, uint32_t target, uint32_t keymask,
                  uint8_t *dist, uint8_t *period)
{
    int L = 2 * n * bits;
    uint64_t total = 1ull << L;
    uint32_t r1[NMAX], r2[NMAX], mask = (1u << bits) - 1u;
    net_t x;
    for (uint64_t g = 0; g < total; ++g) {
        for (int i = 0; i < n; ++i) {
            r1[i] = (uint32_t)(g >> ((i * 2) * bits)) & mask;
            r2[i] = (uint32_t)(g >> ((i * 2 + 1) * bits)) & mask;
        }
        load(&x, n, bits, r1, r2);
        int dw;
        int per = develop(&x, init, target, keymask, NULL, &dw, NULL, 1.0, 1.0, NULL, NULL);
        dist[g] = (uint8_t)dw;
        period[g] = (uint8_t)(per > 255 ? 255 : per);
    }
}

/* Connected components of level sets of `label` under single-bit flips
 * (union-find). comp[g] receives the root. Returns number of components. */
static uint32_t *uf;
static uint32_t findr(uint32_t a)
{
    while (uf[a] != a) { uf[a] = uf[uf[a]]; a = uf[a]; }
    return a;
}
long nd_level_components(int L, const uint8_t *label, uint32_t *comp)
{
    uint64_t total = 1ull << L;
    uf = comp;
    for (uint64_t g = 0; g < total; ++g) uf[g] = (uint32_t)g;
    for (uint64_t g = 0; g < total; ++g)
        for (int b = 0; b < L; ++b) {
            uint64_t h = g ^ (1ull << b);
            if (h < g && label[h] == label[g]) {
                uint32_t ra = findr((uint32_t)g), rb = findr((uint32_t)h);
                if (ra != rb) uf[ra < rb ? rb : ra] = ra < rb ? ra : rb;
            }
        }
    long nc = 0;
    for (uint64_t g = 0; g < total; ++g) {
        comp[g] = findr((uint32_t)g);
        if (comp[g] == g) ++nc;
    }
    return nc;
}

/* Detailed single-mutant classification. For every site:
 *   period[], dist[]   of the mutant
 *   wsame[]            1 if the interaction matrix W is unchanged
 *   tsame[]            1 if the whole developmental trajectory (transient + cycle) is unchanged
 *   asame[]            1 if the attractor (set of cycle states) is unchanged
 * Also returns, through *ptrans, the parent's transient length. */
static uint32_t phist[(1u << NMAX) + 1];
static int Wof(const net_t *x, int i, int j)
{
    if (!x->c[i]) return 0;
    return x->sig[j] * __builtin_popcount(x->a[i] & x->m[j]);
}
void nd_single_detail(int n, int bits, const uint32_t *r1, const uint32_t *r2,
                      uint32_t init, uint32_t target, uint32_t keymask,
                      int *period, int *dist, int *wsame, int *tsame, int *asame, int *ptrans)
{
    net_t x, y;
    load(&x, n, bits, r1, r2);
    int t0p, dw;
    int pp = develop(&x, init, target, keymask, &t0p, &dw, NULL, 1.0, 1.0, NULL, NULL);
    int tp = t0p + pp;
    memcpy(phist, hist, tp * sizeof *phist);
    *ptrans = t0p;
    uint32_t q1[NMAX], q2[NMAX];
    for (int i = 0; i < n; ++i)
        for (int w = 0; w < 2; ++w)
            for (int b = 0; b < bits; ++b) {
                memcpy(q1, r1, n * sizeof *q1);
                memcpy(q2, r2, n * sizeof *q2);
                if (w == 0) q1[i] ^= 1u << b; else q2[i] ^= 1u << b;
                load(&y, n, bits, q1, q2);
                int idx = (i * 2 + w) * bits + b;
                int ws = 1;
                for (int u = 0; u < n && ws; ++u)
                    for (int v = 0; v < n; ++v)
                        if (Wof(&x, u, v) != Wof(&y, u, v)) { ws = 0; break; }
                int t0m, dm;
                int pm = develop(&y, init, target, keymask, &t0m, &dm, NULL, 1.0, 1.0, NULL, NULL);
                int ts = (t0m == t0p && pm == pp);
                for (int u = 0; u < tp && ts; ++u) if (hist[u] != phist[u]) ts = 0;
                int as = (pm == pp);
                for (int u = t0p; u < tp && as; ++u)
                    if (!(stamp[phist[u]] == stamp_run && stamp_t[phist[u]] >= t0m)) as = 0;
                period[idx] = pm; dist[idx] = dm; wsame[idx] = ws; tsame[idx] = ts; asame[idx] = as;
            }
}

/* Fields h_i(s) of a genotype at state s (for margin statistics). */
void nd_fields(int n, int bits, const uint32_t *r1, const uint32_t *r2, uint32_t s, int *h)
{
    net_t x;
    load(&x, n, bits, r1, r2);
    for (int i = 0; i < n; ++i) {
        int sum = 0;
        for (int j = 0; j < n; ++j) if ((s >> j) & 1u) sum += Wof(&x, i, j);
        h[i] = sum;
    }
}
