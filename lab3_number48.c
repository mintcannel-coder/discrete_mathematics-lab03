#include <errno.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#define MAX_TERMS 10000000u

typedef struct {
    long double value;
    long double error_bound;
    unsigned int cutoff;
    int success;
} ZetaResult;

static int read_real(const char *text, long double *out) {
    char *end;
    errno = 0;
    *out = strtold(text, &end);
    return errno != ERANGE && end != text && *end == '\0' && isfinite(*out);
}

static ZetaResult zeta_sum(long double s, long double eps) {
    ZetaResult result = {0.0L, INFINITY, 0u, 0};
    long double sum = 0.0L, compensation = 0.0L;
    for (unsigned int n = 1; n <= MAX_TERMS; ++n) {
        long double term = powl((long double)n, -s);
        long double y = term - compensation;
        long double t = sum + y;
        compensation = (t - sum) - y;
        sum = t;
        long double bound = powl((long double)n, 1.0L-s)/(s-1.0L);
        if (bound < eps || n == MAX_TERMS) {
            result.value = sum;
            result.error_bound = bound;
            result.cutoff = n;
            result.success = bound < eps;
            break;
        }
    }
    return result;
}

static ZetaResult zeta_euler(long double s, long double eps) {
    ZetaResult result = {0.0L, INFINITY, 0u, 0};
    unsigned char *composite = calloc((size_t)MAX_TERMS + 1u, sizeof(*composite));
    if (composite == NULL) return result;
    for (unsigned int p = 2; p <= MAX_TERMS / p; ++p) {
        if (!composite[p]) {
            for (unsigned int multiple = p*p; multiple <= MAX_TERMS; multiple += p)
                composite[multiple] = 1;
        }
    }
    long double log_product = 0.0L;
    unsigned int cutoff = 1024u, next = 2u;
    while (1) {
        if (cutoff > MAX_TERMS) cutoff = MAX_TERMS;
        for (unsigned int n = next; n <= cutoff; ++n) {
            if (n >= 2 && !composite[n])
                log_product -= log1pl(-powl((long double)n, -s));
        }
        long double product = expl(log_product);
        long double tail = powl((long double)cutoff, 1.0L-s)/(s-1.0L);
        long double denominator = 1.0L-powl((long double)cutoff+1.0L, -s);
        long double log_tail_bound = tail / denominator;
        long double bound = product * expm1l(log_tail_bound);
        result.value = product;
        result.error_bound = bound;
        result.cutoff = cutoff;
        result.success = bound < eps;
        if (result.success || cutoff == MAX_TERMS) break;
        next = cutoff + 1u;
        cutoff = cutoff > MAX_TERMS/2u ? MAX_TERMS : cutoff*2u;
    }
    free(composite);
    return result;
}

int main(int argc, char **argv) {
    long double s = 2.0L, eps = 1e-5L;
    if (argc != 1 && argc != 3) {
        fprintf(stderr, "usage: %s [s>1 absolute_epsilon]\n", argv[0]);
        return EXIT_FAILURE;
    }
    if (argc == 3 && (!read_real(argv[1], &s) || !read_real(argv[2], &eps))) {
        fprintf(stderr, "invalid real number.\n");
        return EXIT_FAILURE;
    }
    if (!(s > 1.0L) || !(eps > 0.0L) || eps < 1e-14L) {
        fprintf(stderr, "require s>1 and epsilon>=1e-14.\n");
        return EXIT_FAILURE;
    }
    ZetaResult sum = zeta_sum(s, eps);
    ZetaResult product = zeta_euler(s, eps);
    printf("zeta(s), s=%.8Lf, requested abs error < %.3Le\n", s, eps);
    printf("defining series : %.15Lf  (N=%u, tail <= %.3Le) %s\n",
           sum.value, sum.cutoff, sum.error_bound, sum.success ? "OK" : "LIMIT REACHED");
    printf("euler product   : %.15Lf  (primes <= %u, tail <= %.3Le) %s\n",
           product.value, product.cutoff, product.error_bound, product.success ? "OK" : "LIMIT REACHED");
    if (!sum.success || !product.success) {
        fprintf(stderr, "tolerance not certified for both methods within %u terms.\n", MAX_TERMS);
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
