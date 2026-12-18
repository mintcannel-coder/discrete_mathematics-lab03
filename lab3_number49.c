#include <errno.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#define MAX_N 10000000u

typedef struct {
    uint32_t limit;
    uint32_t *lp;
    uint32_t *phi;
    uint16_t *tau;
    int8_t *mu;
    uint8_t *exp_lp;
    uint32_t *primes;
    size_t primes_count;
} ArithmeticSieve;

static void sieve_free(ArithmeticSieve *s) {
    free(s->lp); free(s->phi); free(s->tau);
    free(s->mu); free(s->exp_lp); free(s->primes);
    *s = (ArithmeticSieve){0};
}

static int sieve_build(ArithmeticSieve *s, uint32_t limit) {
    *s = (ArithmeticSieve){0};
    s->limit = limit;
    size_t len = (size_t)limit + 1u;
    s->lp = calloc(len, sizeof(*s->lp));
    s->phi = calloc(len, sizeof(*s->phi));
    s->tau = calloc(len, sizeof(*s->tau));
    s->mu = calloc(len, sizeof(*s->mu));
    s->exp_lp = calloc(len, sizeof(*s->exp_lp));
    s->primes = malloc(((size_t)limit/2u + 1u)*sizeof(*s->primes));
    if (!s->lp || !s->phi || !s->tau || !s->mu || !s->exp_lp || !s->primes) {
        sieve_free(s);
        return 0;
    }
    s->mu[1] = 1;
    s->phi[1] = 1;
    s->tau[1] = 1;
    for (uint32_t i = 2; i <= limit; ++i) {
        if (s->lp[i] == 0) {
            s->lp[i] = i;
            s->primes[s->primes_count++] = i;
            s->mu[i] = -1;
            s->phi[i] = i - 1;
            s->tau[i] = 2;
            s->exp_lp[i] = 1;
        }
        for (size_t j = 0; j < s->primes_count; ++j) {
            uint32_t p = s->primes[j];
            if (p > s->lp[i] || p > limit/i) break;
            uint32_t v = i*p;
            s->lp[v] = p;
            if (p == s->lp[i]) {
                unsigned int e = s->exp_lp[i];
                s->exp_lp[v] = (uint8_t)(e + 1u);
                s->mu[v] = 0;
                s->phi[v] = s->phi[i]*p;
                s->tau[v] = (uint16_t)((s->tau[i]/(e+1u))*(e+2u));
                break;
            } else {
                s->exp_lp[v] = 1;
                s->mu[v] = (int8_t)-s->mu[i];
                s->phi[v] = s->phi[i]*(p-1u);
                s->tau[v] = (uint16_t)(2u*s->tau[i]);
            }
        }
    }
    return 1;
}

static int parse_uint(const char *text, uint32_t *out) {
    char *end;
    errno = 0;
    unsigned long v = strtoul(text, &end, 10);
    if (errno || end == text || *end != '\0' || v > MAX_N || v == 0) return 0;
    *out = (uint32_t)v;
    return 1;
}

int main(int argc, char **argv) {
    uint32_t limit = MAX_N, sample = 360u;
    if (argc != 1 && argc != 2 && argc != 3) {
        fprintf(stderr, "usage: %s [limit 1..10000000] [sample 1..limit]\n", argv[0]);
        return EXIT_FAILURE;
    }
    if (argc >= 2 && !parse_uint(argv[1], &limit)) {
        fprintf(stderr, "invalid limit.\n");
        return EXIT_FAILURE;
    }
    if (argc == 3 && !parse_uint(argv[2], &sample)) {
        fprintf(stderr, "invalid sample.\n");
        return EXIT_FAILURE;
    }
    if (sample > limit) sample = limit;
    ArithmeticSieve s;
    if (!sieve_build(&s, limit)) {
        fprintf(stderr, "memory allocation failed.\n");
        return EXIT_FAILURE;
    }
    printf("linear sieve: n=1..%" PRIu32 "; found %zu primes\n", limit, s.primes_count);
    printf("n\tmu(n)\tphi(n)\ttau(n)\n");
    uint32_t examples[] = {1,2,3,4,6,12,30,60,360,1000,MAX_N};
    for (size_t i = 0; i < sizeof(examples)/sizeof(examples[0]); ++i) {
        uint32_t n = examples[i];
        if (n <= limit)
            printf("%" PRIu32 "\t%d\t%" PRIu32 "\t%u\n",
                   n, (int)s.mu[n], s.phi[n], (unsigned int)s.tau[n]);
    }
    printf("chosen n=%" PRIu32 ": mu=%d, phi=%" PRIu32 ", tau=%u\n",
           sample, (int)s.mu[sample], s.phi[sample], (unsigned int)s.tau[sample]);
    int64_t mu_sum = 0;
    uint64_t phi_sum = 0, tau_sum = 0;
    for (uint32_t i = 1; i <= limit; ++i) {
        mu_sum += s.mu[i]; phi_sum += s.phi[i]; tau_sum += s.tau[i];
    }
    printf("checksums: sum(mu)=%" PRId64 ", sum(phi)=%" PRIu64 ", sum(tau)=%" PRIu64 "\n",
           mu_sum, phi_sum, tau_sum);
    sieve_free(&s);
    return EXIT_SUCCESS;
}
