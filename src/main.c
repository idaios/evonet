#include <stdlib.h>
#include <string.h>
#include <errno.h>
#include <time.h>
#include "evonet.h"

static FILE *open_out(const char *prefix, const char *suffix)
{
    char path[1100];
    snprintf(path, sizeof path, "%s.%s", prefix, suffix);
    FILE *f = fopen(path, "w");
    if (!f) {
        fprintf(stderr, "evonet: cannot write %s: %s\n", path, strerror(errno));
        exit(1);
    }
    return f;
}

int main(int argc, char **argv)
{
    params P;
    char err[1024] = "";

    params_default(&P);
    if (params_parse(&P, argc, argv, err, sizeof err) || params_validate(&P, err, sizeof err)) {
        fprintf(stderr, "evonet: %s\n", err);
        return 1;
    }

    FILE *info = open_out(P.out_prefix, "info.txt");
    fprintf(info, "command\t");
    for (int i = 0; i < argc; ++i) fprintf(info, "%s%s", i ? " " : "", argv[i]);
    fprintf(info, "\n");
    params_write(&P, info);
    fflush(info);

    FILE *stats = open_out(P.out_prefix, "stats.tsv");
    FILE *pop = P.dump_freq > 0 ? open_out(P.out_prefix, "pop.tsv") : NULL;

    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    outputs out = {.stats = stats, .pop = pop};
    if (P.trans_from >= 0) out.trans = open_out(P.out_prefix, "trans.tsv");
    if (P.lineage_out > 0) out.lineage = open_out(P.out_prefix, "lineage.tsv");
    long last = run_simulation(&P, &out, err, sizeof err);
    clock_gettime(CLOCK_MONOTONIC, &t1);

    fclose(stats);
    if (pop) fclose(pop);
    if (out.trans) fclose(out.trans);
    if (out.lineage) fclose(out.lineage);
    if (last < 0) {
        fprintf(stderr, "evonet: %s\n", err);
        fprintf(info, "error\t%s\n", err);
        fclose(info);
        return 1;
    }
    fprintf(info, "final_generation\t%ld\n", last);
    fprintf(info, "seconds\t%.3f\n", (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec));
    fclose(info);
    return 0;
}
