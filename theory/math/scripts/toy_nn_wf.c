/* Wright-Fisher population on a two-level landscape on {0,1}^L, used by
 * check_finiteN.py (Proposition 2.3 and Section 5 of idea1_neighbourhoods.md).
 *
 * Landscape file: 2^L lines, fitness of genotype g (line g).
 * Haploid WF, N individuals, fitness-proportional parents, Poisson(U) uniformly
 * placed bit flips per offspring (as evonet).  Starts monomorphic at genotype
 * g0.  After BURN generations, every REC generations records the mean of
 * nu(g) = fraction of single mutants of g with fitness equal to w(g), over
 * individuals with fitness wtop.  Prints the time average and its batch
 * standard error (20 batches).
 *
 * Usage: toy_nn_wf LANDSCAPE L N U GENS BURN REC SEED g0 wtop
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
    for (int i = 0; i < 4; ++i) {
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
static int pick(const double *cum, int n, double x)
{
    int lo = 0, hi = n - 1;
    while (lo < hi) { int mid = (lo + hi) / 2; if (cum[mid] > x) hi = mid; else lo = mid + 1; }
    return lo;
}

int main(int argc, char **argv)
{
    if (argc < 11) { fprintf(stderr, "usage: see source\n"); return 1; }
    int L = atoi(argv[2]), N = atoi(argv[3]);
    double U = atof(argv[4]);
    long gens = atol(argv[5]), burn = atol(argv[6]), rec = atol(argv[7]);
    seed_rng(strtoull(argv[8], NULL, 10));
    uint32_t g0 = (uint32_t)atol(argv[9]);
    double wtop = atof(argv[10]);
    int G = 1 << L;
    double *w = malloc(sizeof(double) * G), *nu = malloc(sizeof(double) * G);
    FILE *f = fopen(argv[1], "r");
    for (int g = 0; g < G; ++g) if (fscanf(f, "%lf", &w[g]) != 1) return 1;
    fclose(f);
    for (int g = 0; g < G; ++g) {
        int c = 0;
        for (int i = 0; i < L; ++i) c += w[g ^ (1 << i)] == w[g];
        nu[g] = (double)c / L;
    }
    uint32_t *a = malloc(sizeof(uint32_t) * N), *b = malloc(sizeof(uint32_t) * N);
    double *cum = malloc(sizeof(double) * N);
    for (int i = 0; i < N; ++i) a[i] = g0;
    int nb = 20;
    double bs[20] = {0}; long bn[20] = {0};
    long nrec = (gens - burn) / rec;
    long k = 0;
    for (long t = 0; t < gens; ++t) {
        if (t >= burn && (t - burn) % rec == 0) {
            double sm = 0; int c = 0;
            for (int i = 0; i < N; ++i) if (w[a[i]] == wtop) { sm += nu[a[i]]; ++c; }
            if (c) { int bi = (int)(k * nb / (nrec + 1)); bs[bi] += sm / c; bn[bi]++; }
            ++k;
        }
        double tot = 0;
        for (int i = 0; i < N; ++i) { tot += w[a[i]]; cum[i] = tot; }
        for (int i = 0; i < N; ++i) {
            uint32_t g = a[pick(cum, N, unif() * tot)];
            for (int m = poisson(U); m > 0; --m) g ^= 1u << (next() % (uint64_t)L);
            b[i] = g;
        }
        uint32_t *tmp = a; a = b; b = tmp;
    }
    double mean = 0, m2 = 0; int used = 0;
    for (int i = 0; i < nb; ++i) if (bn[i]) { double v = bs[i] / bn[i]; mean += v; m2 += v * v; ++used; }
    mean /= used;
    double se = sqrt((m2 / used - mean * mean) / (used - 1));
    printf("%.6f\t%.6f\n", mean, se);
    return 0;
}
