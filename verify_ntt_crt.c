#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <inttypes.h>
#include <string.h>
#include <ctype.h>

typedef unsigned __int128 u128;

/* Two 62-bit NTT-friendly primes with 2^21 | (p - 1):
 *   P1 = 4179340454199820289 = 29 * 2^57 + 1 (primitive root 3)
 *   P2 = 1945555039024054273 = 27 * 2^56 + 1 (primitive root 5)
 * Product P1 * P2 = 8.1311e36 > 2^122.6 >> max T(k) (~2^117.4).
 * Zero floating-point arithmetic anywhere.
 */
static const uint64_t P1 = 4179340454199820289ULL, G1 = 3ULL;
static const uint64_t P2 = 1945555039024054273ULL, G2 = 5ULL;

static inline uint64_t mulmod(uint64_t a, uint64_t b, uint64_t mod) {
    return (uint64_t)(((u128)a * (u128)b) % mod);
}

static uint64_t powmod(uint64_t a, uint64_t e, uint64_t mod) {
    uint64_t r = 1;
    while (e) {
        if (e & 1) r = mulmod(r, a, mod);
        a = mulmod(a, a, mod);
        e >>= 1;
    }
    return r;
}

static void ntt(uint64_t *a, size_t n, int invert, uint64_t mod, uint64_t root) {
    for (size_t i = 1, j = 0; i < n; i++) {
        size_t bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) { uint64_t t = a[i]; a[i] = a[j]; a[j] = t; }
    }
    for (size_t len = 2; len <= n; len <<= 1) {
        uint64_t wlen = powmod(root, (mod - 1) / len, mod);
        if (invert) wlen = powmod(wlen, mod - 2, mod);
        for (size_t i = 0; i < n; i += len) {
            uint64_t w = 1;
            size_t half = len >> 1;
            for (size_t j = 0; j < half; j++) {
                uint64_t u = a[i + j];
                uint64_t v = mulmod(a[i + j + half], w, mod);
                uint64_t s = u + v; if (s >= mod) s -= mod;
                uint64_t d = (u >= v) ? (u - v) : (u + mod - v);
                a[i + j] = s;
                a[i + j + half] = d;
                w = mulmod(w, wlen, mod);
            }
        }
    }
    if (invert) {
        uint64_t n_inv = powmod((uint64_t)n, mod - 2, mod);
        for (size_t i = 0; i < n; i++) a[i] = mulmod(a[i], n_inv, mod);
    }
}

static void print_u128(u128 v) {
    char buf[64];
    int idx = 0;
    if (v == 0) { putchar('0'); return; }
    while (v > 0) { buf[idx++] = '0' + (int)(v % 10); v /= 10; }
    while (idx--) putchar(buf[idx]);
}

static int parse_witness_json(const char *path, size_t *out_N, uint64_t *out_D, uint64_t **out_H) {
    FILE *fp = fopen(path, "rb");
    if (!fp) return -1;
    fseek(fp, 0, SEEK_END);
    long sz = ftell(fp);
    fseek(fp, 0, SEEK_SET);
    char *buf = (char *)malloc((size_t)sz + 1);
    if (!buf || fread(buf, 1, (size_t)sz, fp) != (size_t)sz) { fclose(fp); free(buf); return -1; }
    buf[sz] = '\0';
    fclose(fp);

    char *pN = strstr(buf, "\"N\"");
    char *pD = strstr(buf, "\"D\"");
    char *pH = strstr(buf, "\"H\"");
    if (!pN || !pD || !pH) { free(buf); return -2; }

    pN = strchr(pN, ':'); pD = strchr(pD, ':'); pH = strchr(pH, '[');
    if (!pN || !pD || !pH) { free(buf); return -3; }

    size_t N = (size_t)strtoull(pN + 1, NULL, 10);
    uint64_t D = (uint64_t)strtoull(pD + 1, NULL, 10);
    uint64_t *H = (uint64_t *)malloc(N * sizeof(uint64_t));
    if (!H) { free(buf); return -4; }

    char *cur = pH + 1;
    for (size_t i = 0; i < N; i++) {
        while (*cur && !isdigit((unsigned char)*cur)) cur++;
        if (!*cur) { free(H); free(buf); return -5; }
        H[i] = (uint64_t)strtoull(cur, &cur, 10);
    }
    free(buf);
    *out_N = N; *out_D = D; *out_H = H;
    return 0;
}

int main(int argc, char **argv) {
    const char *path = (argc > 1) ? argv[1] : "construction.json";
    size_t N = 0; uint64_t D = 0; uint64_t *H = NULL;
    if (parse_witness_json(path, &N, &D, &H) != 0) { fprintf(stderr, "Failed to parse %s\n", path); return 1; }

    u128 sumH = 0;
    for (size_t i = 0; i < N; i++) {
        if (H[i] > D) { fprintf(stderr, "Bounds check failed at i=%zu\n", i); return 1; }
        sumH += H[i];
    }
    if (2 * sumH != (u128)N * (u128)D) { fprintf(stderr, "Exact mass check failed\n"); return 1; }

    size_t M = 1;
    while (M < 2 * N - 1) M <<= 1;

    uint64_t *a1 = (uint64_t *)calloc(M, sizeof(uint64_t));
    uint64_t *b1 = (uint64_t *)calloc(M, sizeof(uint64_t));
    uint64_t *a2 = (uint64_t *)calloc(M, sizeof(uint64_t));
    uint64_t *b2 = (uint64_t *)calloc(M, sizeof(uint64_t));

    for (size_t i = 0; i < N; i++) {
        uint64_t hi = H[i];
        uint64_t gi_rev = D - H[N - 1 - i];
        a1[i] = hi % P1; b1[i] = gi_rev % P1;
        a2[i] = hi % P2; b2[i] = gi_rev % P2;
    }

    ntt(a1, M, 0, P1, G1); ntt(b1, M, 0, P1, G1);
    for (size_t i = 0; i < M; i++) a1[i] = mulmod(a1[i], b1[i], P1);
    ntt(a1, M, 1, P1, G1);

    ntt(a2, M, 0, P2, G2); ntt(b2, M, 0, P2, G2);
    for (size_t i = 0; i < M; i++) a2[i] = mulmod(a2[i], b2[i], P2);
    ntt(a2, M, 1, P2, G2);

    uint64_t inv_p1_mod_p2 = powmod(P1 % P2, P2 - 2, P2);
    u128 maxT = 0;
    int64_t best_k = 0;
    int ties = 0;
    for (size_t m = 0; m < 2 * N - 1; m++) {
        uint64_t r1 = a1[m], r2 = a2[m];
        uint64_t r1_mod_p2 = r1 % P2;
        uint64_t diff = (r2 >= r1_mod_p2) ? (r2 - r1_mod_p2) : (r2 + P2 - r1_mod_p2);
        uint64_t t = mulmod(diff, inv_p1_mod_p2, P2);
        u128 val = (u128)r1 + (u128)P1 * (u128)t;
        if (val > maxT) { maxT = val; best_k = (int64_t)m - (int64_t)(N - 1); ties = 1; }
        else if (val == maxT) { ties++; }
    }

    u128 directT = 0;
    for (int64_t i = 0; i < (int64_t)N; i++) {
        int64_t j = i - best_k;
        if (j >= 0 && j < (int64_t)N) directT += (u128)H[i] * (u128)(D - H[j]);
    }
    if (directT != maxT) { fprintf(stderr, "Direct cross-check mismatch!\n"); return 2; }

    printf("[verify_ntt_crt] N=%zu D=%" PRIu64 " | best_k=%+" PRId64 " (ties=%d) | maxT=", N, D, best_k, ties);
    print_u128(maxT);
    printf(" | PASS\n");
    free(H); free(a1); free(b1); free(a2); free(b2);
    return 0;
}
