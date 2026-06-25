/*
 * prp42.c  --  Probabilistic primality verification (PRP) of the candidate
 *
 *     N = 1 + (100^(1+E) - 1) * 42 / 99      with E = 42158
 *
 * In decimal N is the near-repdigit  "4242...4243"  (84318 digits):
 * the digit-pair "42" repeated 42159 times, with the final digit bumped to 3.
 *
 * Strategy (ordered from cheapest to most expensive):
 *   1. exact construction of N + digit-count assertion;
 *   2. trial division by small primes (cheap filter);
 *   3. strong base-2 Miller-Rabin (fast rejection / sanity);
 *   4. authoritative BPSW via GMP's mpz_probab_prime_p (no known counterexample);
 *   5. K extra independent strong Miller-Rabin rounds with random bases,
 *      run in parallel across all OpenMP threads (this is where the cores help;
 *      each modular exponentiation is independent and embarrassingly parallel).
 *
 * A single thread owns its own copy of N and its own scratch variables, so no
 * mpz_t is shared mutably between threads.
 *
 * Build: see Makefile.  Tunables via CLI:  ./prp42 [exponent E] [extra MR rounds K]
 *
 * Author: Carlo Corti  (assisted by Sofia / Claude)
 * License: MIT
 */

#include <gmp.h>
#include <omp.h>

#include <inttypes.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* ----- defaults --------------------------------------------------------- */
#define DEFAULT_EXPONENT 42158UL   /* the "1+42158" in the expression        */
#define DEFAULT_EXTRA_MR 32        /* independent random-base MR rounds       */
#define SMALL_PRIME_LIMIT 1000000UL /* trial-division bound                   */

/* ----- timing helper ---------------------------------------------------- */
static double wall(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (double)t.tv_sec + (double)t.tv_nsec * 1e-9;
}

/* ----- build N exactly --------------------------------------------------- */
/* N = 1 + (100^(1+E) - 1) * 42 / 99
 * Note 100^(1+E) - 1 is always divisible by 99 (since 100 == 1 mod 99),
 * so the division is exact.                                                  */
static void build_N(mpz_t N, unsigned long E) {
    mpz_t t;
    mpz_init(t);

    mpz_ui_pow_ui(t, 100UL, 1UL + E); /* t = 100^(1+E)            */
    mpz_sub_ui(t, t, 1UL);            /* t = 100^(1+E) - 1        */
    mpz_divexact_ui(t, t, 99UL);      /* t = (...)/99  (exact)    */
    mpz_mul_ui(t, t, 42UL);           /* t = 42 * (...)           */
    mpz_add_ui(N, t, 1UL);            /* N = 1 + ...              */

    mpz_clear(t);
}

/* ----- trial division by small primes ----------------------------------- */
/* Scans odd candidates via a 6k+/-1 wheel up to min(limit, floor(sqrt(N))).
 * Returns the smallest factor found (a proper divisor < N), or 0 if none.
 * Sets *proven_prime to true iff the scan reached floor(sqrt(N)) with no
 * factor -> N is then certainly prime (only happens for small N).            */
static unsigned long trial_division(const mpz_t N, unsigned long limit,
                                    bool *proven_prime) {
    *proven_prime = false;

    /* effective bound = min(limit, floor(sqrt(N)))                          */
    mpz_t root;
    mpz_init(root);
    mpz_sqrt(root, N);
    unsigned long bound = limit;
    bool root_fits = (mpz_cmp_ui(root, limit) <= 0);
    if (root_fits) bound = mpz_get_ui(root); /* sqrt(N) <= limit -> use it    */
    mpz_clear(root);

    if (mpz_cmp_ui(N, 2UL) >= 0 && mpz_divisible_ui_p(N, 2UL)) {
        if (mpz_cmp_ui(N, 2UL) != 0) return 2UL;
    }
    if (mpz_cmp_ui(N, 3UL) > 0 && mpz_divisible_ui_p(N, 3UL)) return 3UL;

    for (unsigned long k = 5UL; k <= bound; k += 6UL) {
        if (mpz_cmp_ui(N, k) <= 0) break;            /* k >= N: stop          */
        if (mpz_divisible_ui_p(N, k)) return k;
        if (mpz_cmp_ui(N, k + 2UL) <= 0) break;
        if (mpz_divisible_ui_p(N, k + 2UL)) return k + 2UL;
    }

    /* if we exhausted the true sqrt bound, N has no factor <= sqrt(N) -> prime */
    if (root_fits) *proven_prime = true;
    return 0UL;
}

/* ----- strong Miller-Rabin for a single base ----------------------------- */
/* Pre-decomposed N-1 = d * 2^s passed in to avoid recomputation per call.
 * Each thread passes its OWN scratch mpz_t variables.
 * Returns true if N is a strong probable prime to base a.                    */
static bool strong_mr(const mpz_t N, const mpz_t Nm1, const mpz_t d,
                      unsigned long s, const mpz_t a,
                      mpz_t x /* scratch */) {
    mpz_powm(x, a, d, N);                 /* x = a^d mod N                    */
    if (mpz_cmp_ui(x, 1UL) == 0 || mpz_cmp(x, Nm1) == 0)
        return true;
    for (unsigned long r = 1; r < s; ++r) {
        mpz_powm_ui(x, x, 2UL, N);        /* x = x^2 mod N                    */
        if (mpz_cmp(x, Nm1) == 0) return true;
        if (mpz_cmp_ui(x, 1UL) == 0) return false; /* nontrivial sqrt of 1   */
    }
    return false;
}

int main(int argc, char **argv) {
    unsigned long E = DEFAULT_EXPONENT;
    int extra_mr = DEFAULT_EXTRA_MR;

    if (argc >= 2) E = strtoul(argv[1], NULL, 10);
    if (argc >= 3) extra_mr = (int)strtol(argv[2], NULL, 10);

    printf("=== PRP verification of N = 1 + (100^(1+%lu) - 1) * 42 / 99 ===\n", E);

    double t0 = wall();

    /* 1. build N --------------------------------------------------------- */
    mpz_t N;
    mpz_init(N);
    build_N(N, E);
    size_t ndigits = mpz_sizeinbase(N, 10);
    size_t nbits = mpz_sizeinbase(N, 2);
    printf("[build]  %zu decimal digits, %zu bits   (%.2fs)\n",
           ndigits, nbits, wall() - t0);

    /* quick structural sanity: first/last few digits should be 4242..4243   */
    {
        char *s = mpz_get_str(NULL, 10, N);
        char head[9], tail[9];
        memcpy(head, s, 8); head[8] = '\0';
        size_t L = strlen(s);
        memcpy(tail, s + L - 8, 8); tail[8] = '\0';
        printf("[build]  head=%s ... tail=%s\n", head, tail);
        free(s);
    }

    /* even/parity quick check ------------------------------------------- */
    if (mpz_even_p(N)) {
        printf("[result] COMPOSITE (even).\n");
        mpz_clear(N);
        return 0;
    }

    /* 2. trial division -------------------------------------------------- */
    double t1 = wall();
    bool tprime = false;
    unsigned long f = trial_division(N, SMALL_PRIME_LIMIT, &tprime);
    printf("[trial]  small-prime division up to %lu   (%.2fs)\n",
           SMALL_PRIME_LIMIT, wall() - t1);
    if (f != 0UL) {
        printf("[result] COMPOSITE: small factor %lu found.\n", f);
        mpz_clear(N);
        return 0;
    }
    if (tprime) {
        printf("[result] PRIME (proven by full trial division up to sqrt(N)).\n");
        mpz_clear(N);
        return 0;
    }

    /* pre-decompose N-1 = d * 2^s --------------------------------------- */
    mpz_t Nm1, d;
    mpz_init(Nm1);
    mpz_init(d);
    mpz_sub_ui(Nm1, N, 1UL);
    unsigned long s = mpz_scan1(Nm1, 0); /* index of lowest set bit = v2(N-1) */
    mpz_tdiv_q_2exp(d, Nm1, s);          /* d = (N-1) >> s                    */

    /* 3. strong base-2 MR (fast reject) --------------------------------- */
    double t2 = wall();
    {
        mpz_t a, x;
        mpz_init_set_ui(a, 2UL);
        mpz_init(x);
        bool ok2 = strong_mr(N, Nm1, d, s, a, x);
        printf("[MR-2]   strong base-2 Miller-Rabin: %s   (%.2fs)\n",
               ok2 ? "PASS" : "FAIL", wall() - t2);
        mpz_clear(a);
        mpz_clear(x);
        if (!ok2) {
            printf("[result] COMPOSITE (failed base-2 strong MR).\n");
            mpz_clear(N); mpz_clear(Nm1); mpz_clear(d);
            return 0;
        }
    }

    /* 4. authoritative BPSW (GMP) --------------------------------------- */
    /* mpz_probab_prime_p in modern GMP runs a Baillie-PSW test plus
     * additional Miller-Rabin rounds; for this size BPSW is the de-facto
     * standard "probable prime" certificate. reps here only adds MR rounds. */
    double t3 = wall();
    int bpsw = mpz_probab_prime_p(N, 0); /* 0 reps -> just the built-in BPSW  */
    /* mpz_probab_prime_p returns: 2 = definitely prime (only for small n),
     * 1 = probably prime, 0 = composite.                                     */
    printf("[BPSW]   GMP probab_prime_p -> %d (%s)   (%.2fs)\n",
           bpsw, bpsw ? "probable prime" : "COMPOSITE", wall() - t3);
    if (bpsw == 0) {
        printf("[result] COMPOSITE (BPSW).\n");
        mpz_clear(N); mpz_clear(Nm1); mpz_clear(d);
        return 0;
    }

    /* 5. K independent random-base strong MR rounds, in parallel --------- */
    double t4 = wall();
    int failures = 0;
    int nthreads = 0;

    #pragma omp parallel reduction(+:failures)
    {
        #pragma omp single
        nthreads = omp_get_num_threads();

        int tid = omp_get_thread_num();

        /* per-thread RNG, distinct seed */
        gmp_randstate_t rng;
        gmp_randinit_mt(rng);
        gmp_randseed_ui(rng, (unsigned long)(0x9E3779B97F4A7C15ULL ^
                              ((unsigned long)tid * 2654435761UL) ^
                              (unsigned long)time(NULL)));

        /* per-thread copy of N (read-only use, but own it to be safe) */
        mpz_t Nloc, Nm1loc, dloc, a, x, range;
        mpz_init_set(Nloc, N);
        mpz_init_set(Nm1loc, Nm1);
        mpz_init_set(dloc, d);
        mpz_init(a);
        mpz_init(x);
        mpz_init(range);
        mpz_sub_ui(range, Nloc, 3UL); /* bases in [2, N-2] -> random in [0,N-3]+2 */

        #pragma omp for schedule(dynamic)
        for (int i = 0; i < extra_mr; ++i) {
            mpz_urandomm(a, rng, range); /* a in [0, N-4] */
            mpz_add_ui(a, a, 2UL);       /* a in [2, N-2] */
            if (!strong_mr(Nloc, Nm1loc, dloc, s, a, x))
                failures += 1;
        }

        mpz_clear(Nloc); mpz_clear(Nm1loc); mpz_clear(dloc);
        mpz_clear(a); mpz_clear(x); mpz_clear(range);
        gmp_randclear(rng);
    }

    printf("[MR-x]   %d random-base strong MR rounds on %d threads: %d failures   (%.2fs)\n",
           extra_mr, nthreads, failures, wall() - t4);

    /* ----- verdict ------------------------------------------------------ */
    printf("------------------------------------------------------------\n");
    if (failures == 0) {
        printf("[result] PROBABLE PRIME.\n");
        printf("         Passed: base-2 strong MR + BPSW + %d random MR rounds.\n",
               extra_mr);
        printf("         No deterministic primality proof was performed (ECPP/APR-CL).\n");
    } else {
        printf("[result] COMPOSITE (%d random MR rounds reported composite).\n", failures);
    }
    printf("[time]   total wall: %.2fs\n", wall() - t0);

    mpz_clear(N); mpz_clear(Nm1); mpz_clear(d);
    return (failures == 0) ? 0 : 1;
}
