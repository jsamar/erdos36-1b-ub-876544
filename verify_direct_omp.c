#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <inttypes.h>
#include <string.h>
#include <ctype.h>
#include <omp.h>

typedef unsigned __int128 u128;

static void print_u128(u128 v) {
    char buf[64];
    int idx = 0;
    if (v == 0) { putchar('0'); return; }
    while (v > 0) { buf[idx++] = '0' + (int)(v % 10); v /= 10; }
    while (idx--) putchar(buf[idx]);
}

int main(int argc, char **argv) {
    const char *path = (argc > 1) ? argv[1] : "construction.json";
    FILE *fp = fopen(path, "rb");
    if (!fp) { fprintf(stderr, "Cannot open %s\n", path); return 1; }
    fseek(fp, 0, SEEK_END); long sz = ftell(fp); fseek(fp, 0, SEEK_SET);
    char *buf = (char *)malloc((size_t)sz + 1);
    if (!buf || fread(buf, 1, (size_t)sz, fp) != (size_t)sz) return 1;
    buf[sz] = '\0'; fclose(fp);

    int64_t N = (int64_t)strtoull(strchr(strstr(buf, "\"N\""), ':') + 1, NULL, 10);
    uint64_t D = (uint64_t)strtoull(strchr(strstr(buf, "\"D\""), ':') + 1, NULL, 10);
    uint64_t *H = (uint64_t *)malloc((size_t)N * sizeof(uint64_t));
    uint64_t *G = (uint64_t *)malloc((size_t)N * sizeof(uint64_t));

    char *cur = strchr(strstr(buf, "\"H\""), '[') + 1;
    u128 sumH = 0;
    for (int64_t i = 0; i < N; i++) {
        while (*cur && !isdigit((unsigned char)*cur)) cur++;
        H[i] = (uint64_t)strtoull(cur, &cur, 10);
        if (H[i] > D) return 2;
        G[i] = D - H[i];
        sumH += H[i];
    }
    free(buf);
    if (2 * sumH != (u128)N * (u128)D) { fprintf(stderr, "Mass check failed\n"); return 3; }

    u128 global_max = 0;
    int64_t global_k = 0;

    #pragma omp parallel
    {
        u128 local_max = 0;
        int64_t local_k = 0;
        #pragma omp for schedule(dynamic, 256)
        for (int64_t k = -(N - 1); k <= (N - 1); k++) {
            int64_t i0 = (k > 0) ? k : 0;
            int64_t i1 = (k > 0) ? N : (N + k);
            const uint64_t *hp = H + i0;
            const uint64_t *gp = G + (i0 - k);
            int64_t len = i1 - i0;
            u128 s = 0;
            for (int64_t t = 0; t < len; t++) s += (u128)hp[t] * (u128)gp[t];
            if (s > local_max) { local_max = s; local_k = k; }
        }
        #pragma omp critical
        {
            if (local_max > global_max) { global_max = local_max; global_k = local_k; }
        }
    }

    printf("[verify_direct_omp] N=%" PRId64 " D=%" PRIu64 " | best_k=%+" PRId64 " | maxT=", N, D, global_k);
    print_u128(global_max);
    printf(" | PASS\n");
    free(H); free(G);
    return 0;
}
