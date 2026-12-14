/* Two equally fit places with different mutational neighbourhoods.
 *
 * Genotypes are L-bit strings; k = number of 1 bits.
 *   k == 0      place A, fitness 1
 *   k == L      place B, fitness 1
 *   k == 1      single mutant of A, fitness 1 - sA
 *   k == L-1    single mutant of B, fitness 1 - sB
 *   otherwise   fitness wfar
 * If wfar < 0, fitness is multiplicative instead (no epistasis): (1 - sA)^k on
 * the A side (k < L/2) and (1 - sB)^(L-k) on the B side.
 * Haploid Wright-Fisher, N individuals, Poisson(u) bit flips per offspring.
 * With probability r an offspring is a free recombinant of two parents chosen
 * by fitness from the same place (k < L/2 is "A side"), so recombination never
 * mixes the two places.
 *
 * Each replicate starts with N/2 copies of A and N/2 of B and runs until one
 * side is extinct. Output: one line per replicate, "A gens" or "B gens"
 * ("- gens" if neither side was lost by maxgen).
 *
 * Usage: toy_twoplace N L u sA sB wfar r reps seed [maxgen]
 * Build: cc -O2 -o toy_twoplace theory/toy_twoplace.c -lm
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

static uint64_t s[4];
static uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static uint64_t next(void)
{
    uint64_t r = rotl(s[1] * 5, 7) * 9, t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45);
    return r;
}
static double unif(void) { return (next() >> 11) * 0x1.0p-53; }
static void seed_rng(uint64_t x)
{
    for (int i = 0; i < 4; ++i) {          /* splitmix64 */
        uint64_t z = (x += 0x9E3779B97F4A7C15ull);
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
        s[i] = z ^ (z >> 31);
    }
}
static int poisson(double mu)
{
    double L = exp(-mu), p = 1.0;
    int k = 0;
    do { ++k; p *= unif(); } while (p > L);
    return k - 1;
}

static int L_;
static double sA_, sB_, wfar_;
static double fitness(uint32_t g)
{
    int k = __builtin_popcount(g);
    if (wfar_ < 0)
        return 2 * k < L_ ? pow(1.0 - sA_, k) : pow(1.0 - sB_, L_ - k);
    if (k == 0 || k == L_) return 1.0;
    if (k == 1) return 1.0 - sA_;
    if (k == L_ - 1) return 1.0 - sB_;
    return wfar_;
}
static int side(uint32_t g) { return 2 * __builtin_popcount(g) < L_ ? 0 : 1; }

/* index of the first cum[i] > x, cum increasing, cum[n-1] = total */
static int pick(const double *cum, int n, double x)
{
    int lo = 0, hi = n - 1;
    while (lo < hi) {
        int mid = (lo + hi) / 2;
        if (cum[mid] > x) hi = mid; else lo = mid + 1;
    }
    return lo;
}

int main(int argc, char **argv)
{
    if (argc < 10) {
        fprintf(stderr, "usage: %s N L u sA sB wfar r reps seed [maxgen]\n", argv[0]);
        return 1;
    }
    int N = atoi(argv[1]);
    L_ = atoi(argv[2]);
    double u = atof(argv[3]);
    sA_ = atof(argv[4]); sB_ = atof(argv[5]); wfar_ = atof(argv[6]);
    double r = atof(argv[7]);
    int reps = atoi(argv[8]);
    seed_rng(strtoull(argv[9], NULL, 10));
    long maxgen = argc > 10 ? atol(argv[10]) : 200L * N;
    if (L_ < 4 || L_ > 32 || N < 2) { fprintf(stderr, "need 4 <= L <= 32, N >= 2\n"); return 1; }
    uint32_t full = L_ == 32 ? 0xFFFFFFFFu : ((1u << L_) - 1u);

    uint32_t *a = malloc(N * sizeof *a), *b = malloc(N * sizeof *b);
    double *cum = malloc(N * sizeof *cum), *cs[2];
    int *idx[2], cnt[2];
    cs[0] = malloc(N * sizeof(double)); cs[1] = malloc(N * sizeof(double));
    idx[0] = malloc(N * sizeof(int)); idx[1] = malloc(N * sizeof(int));

    for (int rep = 0; rep < reps; ++rep) {
        for (int i = 0; i < N; ++i) a[i] = i < N / 2 ? 0u : full;
        long gen = 0;
        int winner = -1;
        for (; gen < maxgen; ++gen) {
            double tot = 0.0, t2[2] = {0.0, 0.0};
            cnt[0] = cnt[1] = 0;
            for (int i = 0; i < N; ++i) {
                double w = fitness(a[i]);
                tot += w;
                cum[i] = tot;
                int sd = side(a[i]);
                t2[sd] += w;
                cs[sd][cnt[sd]] = t2[sd];
                idx[sd][cnt[sd]++] = i;
            }
            if (cnt[0] == 0) { winner = 1; break; }
            if (cnt[1] == 0) { winner = 0; break; }
            for (int i = 0; i < N; ++i) {
                uint32_t g = a[pick(cum, N, unif() * tot)];
                if (r > 0 && unif() < r) {
                    int sd = side(g);
                    uint32_t h = a[idx[sd][pick(cs[sd], cnt[sd], unif() * t2[sd])]];
                    uint32_t m = (uint32_t)next() & full;
                    g = (g & m) | (h & ~m);
                }
                for (int k = poisson(u); k > 0; --k)
                    g ^= 1u << (next() % (uint64_t)L_);
                b[i] = g;
            }
            uint32_t *t = a; a = b; b = t;
        }
        printf("%c\t%ld\n", winner == 0 ? 'A' : winner == 1 ? 'B' : '-', gen);
    }
    return 0;
}
