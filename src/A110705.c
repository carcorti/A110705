#define _POSIX_C_SOURCE 200809L

#include <ctype.h>
#include <errno.h>
#include <fcntl.h>
#include <gmp.h>
#include <inttypes.h>
#include <limits.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <time.h>
#include <unistd.h>

#ifndef __SIZEOF_INT128__
#error "This program requires a compiler with __uint128_t support."
#endif

#define PROGRAM_NAME "a110705"
#define DEFAULT_BFILE "data/b110705.txt"
#define DEFAULT_HITS "runs/a110705_hits.tsv"
#define DEFAULT_MANIFEST "runs/a110705_manifest.json"
#define DEFAULT_RESULTS "runs/a110705_results.tsv"
#define DEFAULT_PREFIX "runs/a110705"
#define DEFAULT_PFGW "pfgw64"
#define DEFAULT_SIEVE_BOUND 100000u
#define DEFAULT_REPS 25
#define MAX_RETRY_A 8
#define FNV1A64_OFFSET_BASIS UINT64_C(14695981039346656037)
#define FNV1A64_PRIME UINT64_C(1099511628211)

#ifndef A110705_MAX_SUPPORTED_N
#define A110705_MAX_SUPPORTED_N UINT64_C(10000000)
#endif

typedef struct {
    uint32_t p;
    uint32_t r;
} sieve_prime_t;

typedef struct {
    sieve_prime_t *items;
    size_t len;
    uint64_t hash;
} sieve_t;

typedef struct {
    uint64_t *n;
    size_t len;
    size_t cap;
} u64_vec_t;

typedef enum {
    PRP_BACKEND_GMP,
    PRP_BACKEND_FERMAT2
} prp_backend_t;

typedef enum {
    RUN_COMPLETED,
    RUN_MAX_PRP_CALLS_REACHED,
    RUN_TIME_BUDGET_REACHED
} run_status_t;

typedef struct {
    uint64_t n_start;
    uint64_t n_end;
    uint32_t sieve_bound;
    int reps;
    const char *bfile_path;
    const char *hits_path;
    const char *manifest_path;
    const char *results_path;
    const char *prefix;
    const char *pfgw_path;
    const char *survivors_path;
    const char *pfgw_expressions_path;
    uint64_t progress_every;
    prp_backend_t prp_backend;
    bool sieve_only;
    bool pfgw_campaign;
    uint64_t max_prp_calls;
    double stop_after_seconds;
    bool known_only;
    bool self_test;
    int retry_a[MAX_RETRY_A];
    size_t retry_a_len;
} config_t;

typedef struct {
    uint64_t candidates;
    uint64_t structural_rejects;
    uint64_t modular_rejects;
    uint64_t survivors;
    uint64_t prp_calls;
    uint64_t prp_hits;
    uint64_t proven_prime_hits;
    uint64_t hit_count;
    uint64_t known_in_range;
    uint64_t known_survived;
    uint64_t known_prp;
    uint64_t missed_known;
    uint64_t extra_hits;
    uint64_t start_fnv64;
    uint64_t end_fnv64;
    uint64_t hit_stream_fnv64;
    uint64_t last_n_processed;
    bool processed_any;
    bool replay_ok;
    run_status_t run_status;
} stats_t;

typedef enum {
    PFGW_STATUS_MISSING,
    PFGW_STATUS_COMPOSITE,
    PFGW_STATUS_PRP,
    PFGW_STATUS_PROVEN_PRIME,
    PFGW_STATUS_TRIVIAL_PRIME
} pfgw_status_t;

typedef struct {
    uint64_t n;
    bool known;
    pfgw_status_t status;
    char label[32];
    char res64[32];
    double test_seconds;
    double extra_seconds;
    int stage_index;
    int error_stage_index;
    bool pfgw_error_seen;
    bool res64_conflict_seen;
    bool status_conflict_seen;
} survivor_t;

typedef struct {
    survivor_t *items;
    size_t len;
    size_t cap;
} survivor_vec_t;

typedef struct {
    char expressions_path[PATH_MAX];
    char log_path[PATH_MAX];
    char label[32];
    int fft_increment;
    int pfgw_exit_code;
    double wall_seconds;
    size_t expression_count;
    bool skipped_empty_batch;
} pfgw_stage_t;

typedef struct {
    pfgw_stage_t *items;
    size_t len;
    size_t cap;
} stage_vec_t;

static _Noreturn void die(const char *msg) {
    fprintf(stderr, "error: %s\n", msg);
    exit(EXIT_FAILURE);
}

static _Noreturn void die_errno(const char *msg) {
    fprintf(stderr, "error: %s: %s\n", msg, strerror(errno));
    exit(EXIT_FAILURE);
}

static void require_parentless_openable(const char *path);
static void durable_fclose(FILE *f, const char *path);
static void durable_sync_path(const char *path);

static uint64_t fnv1a64_bytes(uint64_t h, const void *data, size_t len) {
    const unsigned char *p = (const unsigned char *)data;
    for (size_t i = 0; i < len; i++) {
        h ^= (uint64_t)p[i];
        h *= FNV1A64_PRIME;
    }
    return h;
}

static uint64_t fnv1a64_u64(uint64_t h, uint64_t x) {
    unsigned char b[8];
    for (int i = 0; i < 8; i++) {
        b[i] = (unsigned char)((x >> (8 * i)) & 0xffu);
    }
    return fnv1a64_bytes(h, b, sizeof(b));
}

static uint64_t mpz_decimal_fnv64(const mpz_t z) {
    char *s = mpz_get_str(NULL, 10, z);
    if (s == NULL) die("mpz_get_str failed");
    uint64_t h = fnv1a64_bytes(FNV1A64_OFFSET_BASIS, s, strlen(s));
    void (*freefunc)(void *, size_t);
    mp_get_memory_functions(NULL, NULL, &freefunc);
    freefunc(s, strlen(s) + 1);
    return h;
}

static uint64_t previous_pn_decimal_fnv64(const mpz_t current) {
    mpz_t previous;
    mpz_init_set(previous, current);
    mpz_add_ui(previous, previous, 57u);
    if (mpz_divisible_ui_p(previous, 100u) == 0) {
        mpz_clear(previous);
        die("candidate does not satisfy the A110705 recurrence");
    }
    mpz_divexact_ui(previous, previous, 100u);
    uint64_t h = mpz_decimal_fnv64(previous);
    mpz_clear(previous);
    return h;
}

static uint64_t parse_u64(const char *s, const char *name) {
    if (!isdigit((unsigned char)s[0])) {
        fprintf(stderr, "invalid %s: expected an unsigned decimal integer: %s\n", name, s);
        exit(EXIT_FAILURE);
    }
    errno = 0;
    char *end = NULL;
    unsigned long long v = strtoull(s, &end, 10);
    if (errno != 0 || end == s || *end != '\0') {
        fprintf(stderr, "invalid %s: %s\n", name, s);
        exit(EXIT_FAILURE);
    }
    return (uint64_t)v;
}

static void validate_n_bound(uint64_t n, const char *name) {
    if (n > A110705_MAX_SUPPORTED_N) {
        fprintf(stderr, "%s too large for this release: %" PRIu64
                " > %" PRIu64 "\n",
                name, n, (uint64_t)A110705_MAX_SUPPORTED_N);
        exit(EXIT_FAILURE);
    }
}

static uint32_t parse_u32(const char *s, const char *name) {
    uint64_t v = parse_u64(s, name);
    if (v > UINT32_MAX) {
        fprintf(stderr, "%s too large for uint32_t: %" PRIu64 "\n", name, v);
        exit(EXIT_FAILURE);
    }
    return (uint32_t)v;
}

static int parse_int(const char *s, const char *name) {
    uint64_t v = parse_u64(s, name);
    if (v > (uint64_t)INT_MAX) {
        fprintf(stderr, "%s too large for int: %" PRIu64 "\n", name, v);
        exit(EXIT_FAILURE);
    }
    return (int)v;
}

static double parse_nonnegative_seconds(const char *s, const char *name) {
    if (!isdigit((unsigned char)s[0])) {
        fprintf(stderr, "invalid %s: expected a non-negative decimal number: %s\n", name, s);
        exit(EXIT_FAILURE);
    }
    bool saw_dot = false;
    for (const char *p = s; *p != '\0'; p++) {
        if (isdigit((unsigned char)*p)) continue;
        if (*p == '.' && !saw_dot) {
            saw_dot = true;
            continue;
        }
        fprintf(stderr, "invalid %s: expected a non-negative decimal number: %s\n", name, s);
        exit(EXIT_FAILURE);
    }
    errno = 0;
    char *end = NULL;
    double v = strtod(s, &end);
    if (errno != 0 || end == s || *end != '\0' || !isfinite(v) || v < 0.0) {
        fprintf(stderr, "invalid %s: %s\n", name, s);
        exit(EXIT_FAILURE);
    }
    return v;
}

static void parse_retry_a_list(config_t *cfg, const char *s) {
    if (s == NULL || s[0] == '\0') die("invalid retry-a list");
    cfg->retry_a_len = 0;
    const char *p = s;
    while (*p != '\0') {
        if (cfg->retry_a_len == MAX_RETRY_A) die("too many retry-a values");
        if (!isdigit((unsigned char)*p)) die("invalid retry-a list");
        errno = 0;
        char *end = NULL;
        unsigned long v = strtoul(p, &end, 10);
        if (errno != 0 || end == p || v == 0 || v > (unsigned long)INT_MAX) {
            die("invalid retry-a list");
        }
        cfg->retry_a[cfg->retry_a_len++] = (int)v;
        if (*end == '\0') break;
        if (*end != ',') die("invalid retry-a list separator");
        p = end + 1;
        if (*p == '\0') die("invalid retry-a list");
    }
}

static void print_usage(FILE *out) {
    fprintf(out,
            "Usage: %s [options]\n"
            "\n"
            "Options:\n"
            "  --n-start N          Inclusive start index (default: 0)\n"
            "  --n-end N            Inclusive end index (default: 27679)\n"
            "                       N must be decimal and <= %" PRIu64 " in this release\n"
            "  --sieve-bound B      Generate small-prime sieve up to B (default: %u)\n"
            "  --reps R             GMP probable-prime repetitions (default: %d)\n"
            "                       Ignored by --pfgw-campaign; PFGW supplies campaign verdicts\n"
            "  --bfile PATH         Known b-file path (default: %s)\n"
            "  --hits PATH          Hit TSV output path (default: %s)\n"
            "  --manifest PATH      Manifest JSON output path (default: %s)\n"
            "  --results PATH       Campaign result TSV path (default: %s)\n"
            "  --prefix PATH        Campaign artifact prefix (default: %s)\n"
            "  --pfgw PATH          External PFGW executable (default: %s)\n"
            "  --retry-a LIST       Comma-separated retry FFT increments (default: 2,3)\n"
            "  --survivors PATH     Optional survivor TSV output\n"
            "  --pfgw-expressions PATH Optional PFGW expression file for survivors\n"
            "  --progress-every N   Print progress every N indices (default: 0/off)\n"
            "  --prp-backend NAME   gmp or fermat2 (default: gmp)\n"
            "                       Ignored by --pfgw-campaign; PFGW supplies campaign verdicts\n"
            "  --sieve-only         Count structural/modular rejects and survivors; no PRP\n"
            "  --pfgw-campaign      Monolithic campaign mode: sieve, call pfgw, parse, retry, manifest\n"
            "  --max-prp-calls N    Stop before PRP call N+1 (default: 0/no limit)\n"
            "  --stop-after-seconds T Stop at candidate boundary after T wall seconds (default: 0/off)\n"
            "  --known-only         PRP-test only b-file terms; not an exhaustive replay\n"
            "  --self-test          Run deterministic internal checks and exit\n"
            "  --help               Show this help\n"
            "\n"
            "Repeated scalar options are accepted with last occurrence winning.\n",
            PROGRAM_NAME, (uint64_t)A110705_MAX_SUPPORTED_N, DEFAULT_SIEVE_BOUND, DEFAULT_REPS, DEFAULT_BFILE,
            DEFAULT_HITS, DEFAULT_MANIFEST, DEFAULT_RESULTS, DEFAULT_PREFIX, DEFAULT_PFGW);
}

static config_t default_config(void) {
    config_t cfg;
    cfg.n_start = 0;
    cfg.n_end = 27679;
    cfg.sieve_bound = DEFAULT_SIEVE_BOUND;
    cfg.reps = DEFAULT_REPS;
    cfg.bfile_path = DEFAULT_BFILE;
    cfg.hits_path = DEFAULT_HITS;
    cfg.manifest_path = DEFAULT_MANIFEST;
    cfg.results_path = DEFAULT_RESULTS;
    cfg.prefix = DEFAULT_PREFIX;
    cfg.pfgw_path = DEFAULT_PFGW;
    cfg.survivors_path = NULL;
    cfg.pfgw_expressions_path = NULL;
    cfg.progress_every = 0;
    cfg.prp_backend = PRP_BACKEND_GMP;
    cfg.sieve_only = false;
    cfg.pfgw_campaign = false;
    cfg.max_prp_calls = 0;
    cfg.stop_after_seconds = 0.0;
    cfg.known_only = false;
    cfg.self_test = false;
    cfg.retry_a[0] = 2;
    cfg.retry_a[1] = 3;
    cfg.retry_a_len = 2;
    return cfg;
}

static config_t parse_args(int argc, char **argv) {
    config_t cfg = default_config();
    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--n-start") == 0 && i + 1 < argc) {
            cfg.n_start = parse_u64(argv[++i], "n-start");
        } else if (strcmp(argv[i], "--n-end") == 0 && i + 1 < argc) {
            cfg.n_end = parse_u64(argv[++i], "n-end");
        } else if (strcmp(argv[i], "--sieve-bound") == 0 && i + 1 < argc) {
            cfg.sieve_bound = parse_u32(argv[++i], "sieve-bound");
        } else if (strcmp(argv[i], "--reps") == 0 && i + 1 < argc) {
            cfg.reps = parse_int(argv[++i], "reps");
        } else if (strcmp(argv[i], "--bfile") == 0 && i + 1 < argc) {
            cfg.bfile_path = argv[++i];
        } else if (strcmp(argv[i], "--hits") == 0 && i + 1 < argc) {
            cfg.hits_path = argv[++i];
        } else if (strcmp(argv[i], "--manifest") == 0 && i + 1 < argc) {
            cfg.manifest_path = argv[++i];
        } else if (strcmp(argv[i], "--results") == 0 && i + 1 < argc) {
            cfg.results_path = argv[++i];
        } else if (strcmp(argv[i], "--prefix") == 0 && i + 1 < argc) {
            cfg.prefix = argv[++i];
        } else if (strcmp(argv[i], "--pfgw") == 0 && i + 1 < argc) {
            cfg.pfgw_path = argv[++i];
        } else if (strcmp(argv[i], "--retry-a") == 0 && i + 1 < argc) {
            parse_retry_a_list(&cfg, argv[++i]);
        } else if (strcmp(argv[i], "--survivors") == 0 && i + 1 < argc) {
            cfg.survivors_path = argv[++i];
        } else if (strcmp(argv[i], "--pfgw-expressions") == 0 && i + 1 < argc) {
            cfg.pfgw_expressions_path = argv[++i];
        } else if (strcmp(argv[i], "--progress-every") == 0 && i + 1 < argc) {
            cfg.progress_every = parse_u64(argv[++i], "progress-every");
        } else if (strcmp(argv[i], "--prp-backend") == 0 && i + 1 < argc) {
            const char *name = argv[++i];
            if (strcmp(name, "gmp") == 0) {
                cfg.prp_backend = PRP_BACKEND_GMP;
            } else if (strcmp(name, "fermat2") == 0) {
                cfg.prp_backend = PRP_BACKEND_FERMAT2;
            } else {
                die("unknown PRP backend; use gmp or fermat2");
            }
        } else if (strcmp(argv[i], "--sieve-only") == 0) {
            cfg.sieve_only = true;
        } else if (strcmp(argv[i], "--pfgw-campaign") == 0) {
            cfg.pfgw_campaign = true;
        } else if (strcmp(argv[i], "--max-prp-calls") == 0 && i + 1 < argc) {
            cfg.max_prp_calls = parse_u64(argv[++i], "max-prp-calls");
        } else if (strcmp(argv[i], "--stop-after-seconds") == 0 && i + 1 < argc) {
            cfg.stop_after_seconds = parse_nonnegative_seconds(argv[++i], "stop-after-seconds");
        } else if (strcmp(argv[i], "--known-only") == 0) {
            cfg.known_only = true;
        } else if (strcmp(argv[i], "--self-test") == 0) {
            cfg.self_test = true;
        } else if (strcmp(argv[i], "--help") == 0) {
            print_usage(stdout);
            exit(EXIT_SUCCESS);
        } else {
            fprintf(stderr, "unknown or incomplete option: %s\n", argv[i]);
            print_usage(stderr);
            exit(EXIT_FAILURE);
        }
    }
    if (cfg.n_end < cfg.n_start) die("n-end must be >= n-start");
    validate_n_bound(cfg.n_start, "n-start");
    validate_n_bound(cfg.n_end, "n-end");
    if (cfg.reps < 1) die("reps must be positive");
    if (cfg.sieve_only && cfg.known_only) die("--sieve-only and --known-only are intentionally separate modes");
    if (cfg.pfgw_campaign && cfg.known_only) die("--pfgw-campaign and --known-only are intentionally separate modes");
    if (cfg.pfgw_campaign && cfg.sieve_only) die("--pfgw-campaign owns its internal sieve-only generation");
    if (cfg.pfgw_campaign && cfg.survivors_path != NULL) die("--pfgw-campaign owns its survivor TSV path; use --prefix");
    if (cfg.pfgw_campaign && cfg.pfgw_expressions_path != NULL) die("--pfgw-campaign owns its PFGW expression paths; use --prefix");
    if (cfg.pfgw_campaign && cfg.max_prp_calls != 0) die("--max-prp-calls applies only to in-process PRP replay, not --pfgw-campaign");
    if (cfg.pfgw_campaign && cfg.stop_after_seconds > 0.0) die("--stop-after-seconds applies only to in-process PRP replay, not --pfgw-campaign");
    return cfg;
}

static void vec_push(u64_vec_t *v, uint64_t x) {
    if (v->len == v->cap) {
        size_t next = (v->cap == 0) ? 32 : v->cap * 2;
        uint64_t *p = realloc(v->n, next * sizeof(*p));
        if (p == NULL) die_errno("realloc");
        v->n = p;
        v->cap = next;
    }
    v->n[v->len++] = x;
}

static void vec_free(u64_vec_t *v) {
    free(v->n);
    v->n = NULL;
    v->len = 0;
    v->cap = 0;
}

static void checked_copy(char *dst, size_t dst_size, const char *src) {
    if (snprintf(dst, dst_size, "%s", src) >= (int)dst_size) die("path too long");
}

static void checked_path(char *dst, size_t dst_size, const char *prefix, const char *suffix) {
    if (snprintf(dst, dst_size, "%s%s", prefix, suffix) >= (int)dst_size) die("path too long");
}

static void survivors_push(survivor_vec_t *v, uint64_t n, bool known) {
    if (v->len == v->cap) {
        size_t next = (v->cap == 0) ? 64 : v->cap * 2;
        survivor_t *p = realloc(v->items, next * sizeof(*p));
        if (p == NULL) die_errno("realloc survivors");
        v->items = p;
        v->cap = next;
    }
    survivor_t *s = &v->items[v->len++];
    memset(s, 0, sizeof(*s));
    s->n = n;
    s->known = known;
    s->status = PFGW_STATUS_MISSING;
    s->stage_index = -1;
    s->error_stage_index = -1;
}

static void survivors_free(survivor_vec_t *v) {
    free(v->items);
    v->items = NULL;
    v->len = 0;
    v->cap = 0;
}

static survivor_t *find_survivor(survivor_vec_t *v, uint64_t n) {
    size_t lo = 0;
    size_t hi = v->len;
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        if (v->items[mid].n == n) return &v->items[mid];
        if (v->items[mid].n < n) {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    return NULL;
}

static void stages_push(stage_vec_t *v, const pfgw_stage_t *stage) {
    if (v->len == v->cap) {
        size_t next = (v->cap == 0) ? 4 : v->cap * 2;
        pfgw_stage_t *p = realloc(v->items, next * sizeof(*p));
        if (p == NULL) die_errno("realloc stages");
        v->items = p;
        v->cap = next;
    }
    v->items[v->len++] = *stage;
}

static void stages_free(stage_vec_t *v) {
    free(v->items);
    v->items = NULL;
    v->len = 0;
    v->cap = 0;
}

static int cmp_u64(const void *a, const void *b) {
    uint64_t x = *(const uint64_t *)a;
    uint64_t y = *(const uint64_t *)b;
    return (x > y) - (x < y);
}

static bool vec_contains(const u64_vec_t *v, uint64_t x) {
    if (v->len == 0) return false;
    return bsearch(&x, v->n, v->len, sizeof(v->n[0]), cmp_u64) != NULL;
}

static uint64_t parse_bfile_u64(char **cursor, const char *field_name) {
    char *p = *cursor;
    while (*p == ' ' || *p == '\t') p++;
    if (!isdigit((unsigned char)*p)) {
        fprintf(stderr, "invalid b-file %s\n", field_name);
        exit(EXIT_FAILURE);
    }
    errno = 0;
    char *end = NULL;
    unsigned long long value = strtoull(p, &end, 10);
    if (errno != 0 || end == p) {
        fprintf(stderr, "invalid b-file %s\n", field_name);
        exit(EXIT_FAILURE);
    }
    *cursor = end;
    return (uint64_t)value;
}

static u64_vec_t read_bfile(const char *path) {
    FILE *f = fopen(path, "r");
    if (f == NULL) die_errno(path);
    u64_vec_t terms = {0};
    char line[256];
    uint64_t expected_index = 1;
    uint64_t prev = 0;
    bool have_prev = false;
    while (fgets(line, sizeof(line), f) != NULL) {
        size_t line_len = strlen(line);
        if (line_len > 0 && line[line_len - 1] != '\n' && !feof(f)) {
            die("b-file row too long");
        }
        char *p = line;
        while (*p == ' ' || *p == '\t') p++;
        if (*p == '\0' || *p == '\n' || *p == '#') continue;
        uint64_t row_index = parse_bfile_u64(&p, "row index");
        uint64_t n = parse_bfile_u64(&p, "value");
        while (*p == ' ' || *p == '\t' || *p == '\r') p++;
        if (*p != '\0' && *p != '\n' && *p != '#') {
            die("unexpected trailing data in b-file row");
        }
        if (row_index != expected_index) die("b-file row indices must be consecutive from 1");
        if (n > A110705_MAX_SUPPORTED_N) die("b-file value exceeds this release's supported range");
        if (have_prev && n <= prev) die("b-file terms are not strictly increasing");
        vec_push(&terms, n);
        expected_index++;
        prev = n;
        have_prev = true;
    }
    if (ferror(f)) die_errno(path);
    if (fclose(f) != 0) die_errno(path);
    if (terms.len == 0) die("b-file contains no terms");
    return terms;
}

static survivor_vec_t read_survivors_tsv(const char *path) {
    FILE *f = fopen(path, "r");
    if (f == NULL) die_errno(path);
    survivor_vec_t survivors = {0};
    char line[512];
    if (fgets(line, sizeof(line), f) == NULL) die("empty survivor TSV");
    if (strncmp(line, "n\tknown_bfile_term", 18) != 0) die("unexpected survivor TSV header");
    while (fgets(line, sizeof(line), f) != NULL) {
        if (line[0] == '\0' || line[0] == '\n') continue;
        char known_text[16];
        unsigned long long n_ull;
        if (sscanf(line, "%llu\t%15s", &n_ull, known_text) != 2) die("bad survivor TSV row");
        bool known;
        if (strcmp(known_text, "true") == 0) {
            known = true;
        } else if (strcmp(known_text, "false") == 0) {
            known = false;
        } else {
            die("bad survivor known_bfile_term value");
        }
        if (survivors.len > 0 && (uint64_t)n_ull <= survivors.items[survivors.len - 1].n) {
            die("survivor TSV terms are not strictly increasing");
        }
        survivors_push(&survivors, (uint64_t)n_ull, known);
    }
    if (ferror(f)) die_errno(path);
    if (fclose(f) != 0) die_errno(path);
    return survivors;
}

static const char *pfgw_status_name(pfgw_status_t status) {
    switch (status) {
        case PFGW_STATUS_MISSING:
            return "MISSING";
        case PFGW_STATUS_COMPOSITE:
            return "COMPOSITE";
        case PFGW_STATUS_PRP:
            return "PRP";
        case PFGW_STATUS_PROVEN_PRIME:
            return "PROVEN_PRIME";
        case PFGW_STATUS_TRIVIAL_PRIME:
            return "TRIVIAL_PRIME";
    }
    return "UNKNOWN";
}

static bool is_positive_pfgw_status(pfgw_status_t status) {
    return status == PFGW_STATUS_PRP ||
           status == PFGW_STATUS_PROVEN_PRIME ||
           status == PFGW_STATUS_TRIVIAL_PRIME;
}

static void trim_trailing_ascii_space(char *s) {
    size_t len = strlen(s);
    while (len > 0 && isspace((unsigned char)s[len - 1])) {
        s[--len] = '\0';
    }
}

static void trim_trailing_prp_separator(char *s) {
    trim_trailing_ascii_space(s);
    size_t len = strlen(s);
    while (len > 0 && (s[len - 1] == '-' || isspace((unsigned char)s[len - 1]))) {
        s[--len] = '\0';
    }
}

static bool accepted_positive_prp_verdict(const char *verdict) {
    if (strcmp(verdict, "PRP") == 0 ||
        strcmp(verdict, "Fermat-PRP") == 0 ||
        strcmp(verdict, "Lucas PRP") == 0 ||
        strcmp(verdict, "Lucas-PRP") == 0) {
        return true;
    }

    size_t len = strlen(verdict);
    static const char suffix[] = "-PRP";
    const size_t suffix_len = sizeof(suffix) - 1u;
    if (len <= suffix_len || strcmp(verdict + len - suffix_len, suffix) != 0) {
        return false;
    }
    for (size_t i = 0; i < len - suffix_len; i++) {
        if (!isdigit((unsigned char)verdict[i])) return false;
    }
    return true;
}

static bool pfgw_line_tail_is_empty(const char *p) {
    while (*p == ' ' || *p == '\t' || *p == '\r') p++;
    return *p == '\n' || *p == '\0';
}

static bool parse_optional_pfgw_timing(const char *p, double *test_s,
                                       double *extra_s) {
    while (*p == ' ' || *p == '\t') p++;
    if (pfgw_line_tail_is_empty(p)) {
        *test_s = 0.0;
        *extra_s = 0.0;
        return true;
    }

    double a = 0.0;
    double b = 0.0;
    int consumed = 0;
    if (sscanf(p, "(%lfs+%lfs)%n", &a, &b, &consumed) != 2 ||
        consumed <= 0 || !isfinite(a) || !isfinite(b) || a < 0.0 || b < 0.0 ||
        !pfgw_line_tail_is_empty(p + consumed)) {
        return false;
    }
    *test_s = a;
    *extra_s = b;
    return true;
}

static void set_survivor_result(survivor_t *s, pfgw_status_t status, const char *label,
                                const char *res64, double test_s, double extra_s,
                                int stage_index) {
    if (s->status != PFGW_STATUS_MISSING) {
        if (is_positive_pfgw_status(s->status)) {
            if (!is_positive_pfgw_status(status) || s->status != status) {
                s->status_conflict_seen = true;
                fprintf(stderr,
                        "warning: status conflict for n=%" PRIu64
                        ": previous=%s new=%s stage=%d\n",
                        s->n, pfgw_status_name(s->status),
                        pfgw_status_name(status), stage_index);
            }
            return;
        }
        if (is_positive_pfgw_status(status)) {
            s->status_conflict_seen = true;
            fprintf(stderr,
                    "warning: status conflict for n=%" PRIu64
                    ": previous=%s new=%s stage=%d\n",
                    s->n, pfgw_status_name(s->status),
                    pfgw_status_name(status), stage_index);
            return;
        }
        if (s->status == PFGW_STATUS_COMPOSITE && status == PFGW_STATUS_COMPOSITE &&
            s->res64[0] != '\0' && res64 != NULL && res64[0] != '\0' &&
            strcmp(s->res64, res64) != 0) {
            s->res64_conflict_seen = true;
            fprintf(stderr,
                    "warning: RES64 conflict for n=%" PRIu64 ": previous=%s new=%s stage=%d\n",
                    s->n, s->res64, res64, stage_index);
            return;
        }
        if (!is_positive_pfgw_status(status) && s->res64[0] != '\0') return;
    }
    s->status = status;
    checked_copy(s->label, sizeof(s->label), label);
    checked_copy(s->res64, sizeof(s->res64), res64 == NULL ? "" : res64);
    s->test_seconds = test_s;
    s->extra_seconds = extra_s;
    s->stage_index = stage_index;
}

static bool parse_pfgw_summary_line(const char *line, uint64_t *n_out,
                                    pfgw_status_t *status_out, char *label,
                                    size_t label_size, char *res64,
                                    size_t res64_size, double *test_s,
                                    double *extra_s) {
    unsigned long long n_ull = 0;
    char tmp[64];
    double a = 0.0;
    double b = 0.0;

    int consumed = 0;
    if (sscanf(line,
               "1+(100^(1+%llu)-1)*42/99 is composite: RES64: [%31[^]]] (%lfs+%lfs)%n",
               &n_ull, tmp, &a, &b, &consumed) == 4 &&
        consumed > 0 && isfinite(a) && isfinite(b) && a >= 0.0 && b >= 0.0 &&
        pfgw_line_tail_is_empty(line + consumed)) {
        *n_out = (uint64_t)n_ull;
        *status_out = PFGW_STATUS_COMPOSITE;
        checked_copy(label, label_size, "composite");
        checked_copy(res64, res64_size, tmp);
        *test_s = a;
        *extra_s = b;
        return true;
    }

    consumed = 0;
    if (sscanf(line,
               "1+(100^(1+%llu)-1)*42/99 is composite: RES64: [%31[^]]]%n",
               &n_ull, tmp, &consumed) == 2 &&
        consumed > 0 && pfgw_line_tail_is_empty(line + consumed)) {
        *n_out = (uint64_t)n_ull;
        *status_out = PFGW_STATUS_COMPOSITE;
        checked_copy(label, label_size, "composite");
        checked_copy(res64, res64_size, tmp);
        *test_s = 0.0;
        *extra_s = 0.0;
        return true;
    }

    consumed = 0;
    char verdict[64] = "";
    int verdict_start = 0;
    if (sscanf(line, "1+(100^(1+%llu)-1)*42/99 is %n", &n_ull, &verdict_start) == 1 &&
        verdict_start > 0) {
        const char *start = line + verdict_start;
        const char *bang = strchr(start, '!');
        const char *newline = strchr(start, '\n');
        if (bang != NULL && (newline == NULL || bang < newline) &&
            (size_t)(bang - start) < sizeof(verdict)) {
            memcpy(verdict, start, (size_t)(bang - start));
            verdict[bang - start] = '\0';
            consumed = (int)(bang - line + 1);
        } else {
            consumed = 0;
        }
    }
    if (consumed > 0) {
        trim_trailing_ascii_space(verdict);
        if (accepted_positive_prp_verdict(verdict) &&
            parse_optional_pfgw_timing(line + consumed, &a, &b)) {
            trim_trailing_prp_separator(verdict);
            *n_out = (uint64_t)n_ull;
            *status_out = PFGW_STATUS_PRP;
            checked_copy(label, label_size, verdict[0] == '\0' ? "PRP" : verdict);
            res64[0] = '\0';
            *test_s = a;
            *extra_s = b;
            return true;
        }
        if (strcmp(verdict, "prime") == 0 &&
            parse_optional_pfgw_timing(line + consumed, &a, &b)) {
            *n_out = (uint64_t)n_ull;
            *status_out = PFGW_STATUS_PROVEN_PRIME;
            checked_copy(label, label_size, "prime");
            res64[0] = '\0';
            *test_s = a;
            *extra_s = b;
            return true;
        }
    }

    consumed = 0;
    if (sscanf(line, "1+(100^(1+%llu)-1)*42/99 is trivially prime!: %31s%n",
               &n_ull, tmp, &consumed) == 2 &&
        consumed > 0 && pfgw_line_tail_is_empty(line + consumed)) {
        *n_out = (uint64_t)n_ull;
        *status_out = PFGW_STATUS_TRIVIAL_PRIME;
        checked_copy(label, label_size, "trivially prime");
        res64[0] = '\0';
        *test_s = 0.0;
        *extra_s = 0.0;
        return true;
    }

    consumed = 0;
    if (sscanf(line, "1+(100^(1+%llu)-1)*42/99 is composite%n", &n_ull, &consumed) == 1 &&
        consumed > 0 && pfgw_line_tail_is_empty(line + consumed)) {
        *n_out = (uint64_t)n_ull;
        *status_out = PFGW_STATUS_COMPOSITE;
        checked_copy(label, label_size, "composite");
        res64[0] = '\0';
        *test_s = 0.0;
        *extra_s = 0.0;
        return true;
    }

    return false;
}

static bool parse_pfgw_error_line(const char *line, uint64_t *n_out) {
    unsigned long long n_ull = 0;
    int consumed = 0;
    double test_s = 0.0;
    double extra_s = 0.0;
    if (sscanf(line, "1+(100^(1+%llu)-1)*42/99 ERROR DURING PROCESSING!%n",
               &n_ull, &consumed) == 1 &&
        consumed > 0 &&
        parse_optional_pfgw_timing(line + consumed, &test_s, &extra_s)) {
        *n_out = (uint64_t)n_ull;
        return true;
    }
    return false;
}

static bool looks_like_malformed_verdict_line(const char *line_start, const char *expr) {
    while (*line_start == ' ' || *line_start == '\t') line_start++;
    if (expr != line_start) return false;
    const char *expr_end = strstr(expr, ")*42/99");
    if (expr_end == NULL) return true;
    expr_end += strlen(")*42/99");
    while (*expr_end == ' ' || *expr_end == '\t') expr_end++;
    if (isdigit((unsigned char)*expr_end)) return false; /* PFGW progress/echo line */
    if (*expr_end == '\n' || *expr_end == '\0') return false;
    return true;
}

static size_t parse_pfgw_log(const char *path, survivor_vec_t *survivors, int stage_index,
                             uint64_t *unexpected_count, uint64_t *malformed_count) {
    FILE *f = fopen(path, "r");
    if (f == NULL) die_errno(path);
    if (fseek(f, 0, SEEK_END) != 0) die_errno(path);
    long end = ftell(f);
    if (end < 0) die_errno(path);
    if (fseek(f, 0, SEEK_SET) != 0) die_errno(path);
    size_t len = (size_t)end;
    char *text = malloc(len + 1);
    if (text == NULL) die_errno("malloc log");
    if (len > 0 && fread(text, 1, len, f) != len) die_errno(path);
    text[len] = '\0';
    for (size_t i = 0; i < len; i++) {
        if (text[i] == '\r') text[i] = '\n';
    }
    if (fclose(f) != 0) die_errno(path);

    size_t parsed = 0;
    const char *needle = "1+(100^(1+";
    const size_t needle_len = strlen(needle);
    char *p = text;
    while ((p = strstr(p, needle)) != NULL) {
        uint64_t n = 0;
        pfgw_status_t status = PFGW_STATUS_MISSING;
        char label[32] = "";
        char res64[32] = "";
        double test_s = 0.0;
        double extra_s = 0.0;
        char *line_start = p;
        while (line_start > text && line_start[-1] != '\n') line_start--;
        char *logical_start = line_start;
        while (*logical_start == ' ' || *logical_start == '\t') logical_start++;
        if (logical_start != p) {
            p += needle_len;
            continue;
        }
        if (parse_pfgw_error_line(p, &n)) {
            survivor_t *s = find_survivor(survivors, n);
            if (s == NULL) {
                (*unexpected_count)++;
            } else {
                s->pfgw_error_seen = true;
                s->error_stage_index = stage_index;
            }
            p += needle_len;
            continue;
        }
        if (!parse_pfgw_summary_line(p, &n, &status, label, sizeof(label),
                                     res64, sizeof(res64), &test_s, &extra_s)) {
            if (looks_like_malformed_verdict_line(line_start, p)) (*malformed_count)++;
            p += needle_len;
            continue;
        }
        survivor_t *s = find_survivor(survivors, n);
        if (s == NULL) {
            (*unexpected_count)++;
            p += needle_len;
            continue;
        }
        set_survivor_result(s, status, label, res64, test_s, extra_s, stage_index);
        parsed++;
        p += needle_len;
    }
    free(text);
    return parsed;
}

static size_t write_expression_batch(const char *path, const survivor_vec_t *survivors,
                                     bool missing_only) {
    require_parentless_openable(path);
    FILE *f = fopen(path, "w");
    if (f == NULL) die_errno(path);
    size_t count = 0;
    for (size_t i = 0; i < survivors->len; i++) {
        const survivor_t *s = &survivors->items[i];
        if (missing_only && s->status != PFGW_STATUS_MISSING) continue;
        fprintf(f, "1+(100^(1+%" PRIu64 ")-1)*42/99\n", s->n);
        count++;
    }
    durable_fclose(f, path);
    return count;
}

static int run_pfgw_external(const char *pfgw_path, const char *expressions_path,
                             const char *log_path, int fft_increment,
                             double *wall_seconds) {
    require_parentless_openable(log_path);
    struct timespec t0, t1;
    if (clock_gettime(CLOCK_MONOTONIC, &t0) != 0) die_errno("clock_gettime");

    pid_t pid = fork();
    if (pid < 0) die_errno("fork");
    if (pid == 0) {
        int fd = open(log_path, O_WRONLY | O_CREAT | O_TRUNC, 0666);
        if (fd < 0) _exit(127);
        if (dup2(fd, STDOUT_FILENO) < 0) _exit(127);
        if (dup2(fd, STDERR_FILENO) < 0) _exit(127);
        if (fd > STDERR_FILENO) close(fd);
        int devnull = open("/dev/null", O_RDONLY);
        if (devnull < 0) _exit(127);
        if (dup2(devnull, STDIN_FILENO) < 0) _exit(127);
        if (devnull > STDERR_FILENO) close(devnull);
        if (fft_increment > 0) {
            char a_arg[32];
            if (snprintf(a_arg, sizeof(a_arg), "-a%d", fft_increment) >= (int)sizeof(a_arg)) _exit(127);
            execlp(pfgw_path, pfgw_path, a_arg, expressions_path, (char *)NULL);
        } else {
            execlp(pfgw_path, pfgw_path, expressions_path, (char *)NULL);
        }
        _exit(127);
    }

    int status = 0;
    pid_t waited;
    do {
        waited = waitpid(pid, &status, 0);
    } while (waited < 0 && errno == EINTR);
    if (waited < 0) die_errno("waitpid");
    if (clock_gettime(CLOCK_MONOTONIC, &t1) != 0) die_errno("clock_gettime");
    *wall_seconds = (double)(t1.tv_sec - t0.tv_sec) +
                    (double)(t1.tv_nsec - t0.tv_nsec) / 1000000000.0;
    durable_sync_path(log_path);
    if (WIFEXITED(status)) return WEXITSTATUS(status);
    if (WIFSIGNALED(status)) return 128 + WTERMSIG(status);
    return 127;
}

static void write_campaign_results(const char *path, const survivor_vec_t *survivors) {
    require_parentless_openable(path);
    FILE *f = fopen(path, "w");
    if (f == NULL) die_errno(path);
    fprintf(f, "n\tknown_bfile_term\tstatus\tpfgw_label\tres64\ttest_seconds\textra_seconds\tstage_index\tpfgw_error_seen\terror_stage_index\tres64_conflict_seen\tstatus_conflict_seen\n");
    for (size_t i = 0; i < survivors->len; i++) {
        const survivor_t *s = &survivors->items[i];
        fprintf(f, "%" PRIu64 "\t%s\t%s\t%s\t%s\t%.6f\t%.6f\t%d\t%s\t%d\t%s\t%s\n",
                s->n, s->known ? "true" : "false", pfgw_status_name(s->status),
                s->label, s->res64, s->test_seconds, s->extra_seconds, s->stage_index,
                s->pfgw_error_seen ? "true" : "false", s->error_stage_index,
                s->res64_conflict_seen ? "true" : "false",
                s->status_conflict_seen ? "true" : "false");
    }
    durable_fclose(f, path);
}

static void campaign_error_counts(const survivor_vec_t *survivors, uint64_t *pfgw_errors,
                                  uint64_t *res64_conflicts, uint64_t *status_conflicts) {
    *pfgw_errors = 0;
    *res64_conflicts = 0;
    *status_conflicts = 0;
    for (size_t i = 0; i < survivors->len; i++) {
        if (survivors->items[i].pfgw_error_seen) (*pfgw_errors)++;
        if (survivors->items[i].res64_conflict_seen) (*res64_conflicts)++;
        if (survivors->items[i].status_conflict_seen) (*status_conflicts)++;
    }
}

static void campaign_counts(const survivor_vec_t *survivors, uint64_t *missing,
                            uint64_t *composite, uint64_t *prp,
                            uint64_t *proven, uint64_t *trivial) {
    *missing = 0;
    *composite = 0;
    *prp = 0;
    *proven = 0;
    *trivial = 0;
    for (size_t i = 0; i < survivors->len; i++) {
        switch (survivors->items[i].status) {
            case PFGW_STATUS_MISSING:
                (*missing)++;
                break;
            case PFGW_STATUS_COMPOSITE:
                (*composite)++;
                break;
            case PFGW_STATUS_PRP:
                (*prp)++;
                break;
            case PFGW_STATUS_PROVEN_PRIME:
                (*proven)++;
                break;
            case PFGW_STATUS_TRIVIAL_PRIME:
                (*trivial)++;
                break;
        }
    }
}

static void json_write_string(FILE *f, const char *s) {
    fputc('"', f);
    for (const unsigned char *p = (const unsigned char *)s; *p != '\0'; p++) {
        switch (*p) {
            case '"':
                fputs("\\\"", f);
                break;
            case '\\':
                fputs("\\\\", f);
                break;
            case '\b':
                fputs("\\b", f);
                break;
            case '\f':
                fputs("\\f", f);
                break;
            case '\n':
                fputs("\\n", f);
                break;
            case '\r':
                fputs("\\r", f);
                break;
            case '\t':
                fputs("\\t", f);
                break;
            default:
                if (*p < 0x20u) {
                    fprintf(f, "\\u%04x", (unsigned int)*p);
                } else {
                    fputc((int)*p, f);
                }
                break;
        }
    }
    fputc('"', f);
}

static void json_key_string(FILE *f, const char *key, const char *value, bool comma) {
    fprintf(f, "  \"%s\": ", key);
    json_write_string(f, value);
    fprintf(f, "%s\n", comma ? "," : "");
}

static void write_campaign_manifest(const char *path, const config_t *cfg,
                                    const char *generator_manifest,
                                    const char *survivors_path,
                                    const char *results_path,
                                    const survivor_vec_t *survivors,
                                    const stage_vec_t *stages,
                                    uint64_t unexpected_count,
                                    uint64_t malformed_count) {
    uint64_t missing, composite, prp, proven, trivial;
    campaign_counts(survivors, &missing, &composite, &prp, &proven, &trivial);
    uint64_t hit_count = prp + proven + trivial;
    uint64_t pfgw_errors, res64_conflicts, status_conflicts;
    campaign_error_counts(survivors, &pfgw_errors, &res64_conflicts, &status_conflicts);
    bool verifier_conflict_free = (res64_conflicts == 0 && status_conflicts == 0);
    bool pfgw_errors_resolved = (pfgw_errors == 0 || missing == 0);
    bool verifier_anomaly_free = (unexpected_count == 0 && malformed_count == 0);
    bool complete_negative = (missing == 0 && verifier_anomaly_free &&
                              hit_count == 0 && verifier_conflict_free);
    bool partial_classification = (hit_count > 0 && missing > 0);
    const char *status = !verifier_conflict_free ? "verifier_conflict_detected" :
                         (!verifier_anomaly_free ? "incomplete_or_mismatch" :
                          (missing != 0 ? "incomplete_or_mismatch" :
                           (complete_negative ? "completed_negative_interval" :
                            (hit_count > 0 ? "pfgw_hit_detected" : "incomplete_or_mismatch"))));
    double total_wall = 0.0;
    for (size_t i = 0; i < stages->len; i++) total_wall += stages->items[i].wall_seconds;

    require_parentless_openable(path);
    FILE *f = fopen(path, "w");
    if (f == NULL) die_errno(path);
    fprintf(f, "{\n");
    json_key_string(f, "program", PROGRAM_NAME, true);
    json_key_string(f, "sequence", "OEIS A110705", true);
    json_key_string(f, "status", status, true);
    json_key_string(f, "external_process_contract", "only pfgw_path is executed via execlp; PATH is used when pfgw_path contains no slash; argv is [pfgw_path, optional -aN, expressions_path]; stdin is /dev/null; stdout and stderr are captured in the stage log; accepted exit codes are 0,1,2; timeout_seconds is null; parsed verdict counts are authoritative for completeness", true);
    json_key_string(f, "pfgw_path", cfg->pfgw_path, true);
    json_key_string(f, "pfgw_invocation", "execlp(pfgw_path, pfgw_path, optional -aN, expressions_path)", true);
    json_key_string(f, "pfgw_stdin", "/dev/null", true);
    json_key_string(f, "pfgw_stdout_stderr", "stage log file", true);
    fprintf(f, "  \"accepted_pfgw_exit_codes\": [0, 1, 2],\n");
    fprintf(f, "  \"pfgw_timeout_seconds\": null,\n");
    fprintf(f, "  \"pfgw_path_uses_PATH_when_no_slash\": %s,\n", strchr(cfg->pfgw_path, '/') == NULL ? "true" : "false");
    fprintf(f, "  \"n_start\": %" PRIu64 ",\n", cfg->n_start);
    fprintf(f, "  \"n_end\": %" PRIu64 ",\n", cfg->n_end);
    fprintf(f, "  \"max_supported_n\": %" PRIu64 ",\n", (uint64_t)A110705_MAX_SUPPORTED_N);
    fprintf(f, "  \"range_convention\": \"inclusive\",\n");
    fprintf(f, "  \"sieve_bound\": %u,\n", cfg->sieve_bound);
    json_key_string(f, "bfile", cfg->bfile_path, true);
    json_key_string(f, "generator_manifest", generator_manifest, true);
    json_key_string(f, "survivors_tsv", survivors_path, true);
    json_key_string(f, "results_tsv", results_path, true);
    fprintf(f, "  \"expected_survivor_count\": %zu,\n", survivors->len);
    fprintf(f, "  \"composite_count\": %" PRIu64 ",\n", composite);
    fprintf(f, "  \"prp_count\": %" PRIu64 ",\n", prp);
    fprintf(f, "  \"proven_prime_count\": %" PRIu64 ",\n", proven);
    fprintf(f, "  \"trivial_prime_count\": %" PRIu64 ",\n", trivial);
    fprintf(f, "  \"missing_count\": %" PRIu64 ",\n", missing);
    fprintf(f, "  \"unexpected_count\": %" PRIu64 ",\n", unexpected_count);
    fprintf(f, "  \"malformed_count\": %" PRIu64 ",\n", malformed_count);
    fprintf(f, "  \"pfgw_error_count\": %" PRIu64 ",\n", pfgw_errors);
    fprintf(f, "  \"res64_conflict_count\": %" PRIu64 ",\n", res64_conflicts);
    fprintf(f, "  \"status_conflict_count\": %" PRIu64 ",\n", status_conflicts);
    fprintf(f, "  \"partial_classification\": %s,\n", partial_classification ? "true" : "false");
    fprintf(f, "  \"verifier_conflict_free\": %s,\n", verifier_conflict_free ? "true" : "false");
    fprintf(f, "  \"verifier_anomaly_free\": %s,\n", verifier_anomaly_free ? "true" : "false");
    fprintf(f, "  \"pfgw_errors_resolved\": %s,\n", pfgw_errors_resolved ? "true" : "false");
    fprintf(f, "  \"complete_negative_interval\": %s,\n", complete_negative ? "true" : "false");
    fprintf(f, "  \"pfgw_wall_seconds\": %.6f,\n", total_wall);
    fprintf(f, "  \"stages\": [\n");
    for (size_t i = 0; i < stages->len; i++) {
        const pfgw_stage_t *s = &stages->items[i];
        fprintf(f, "    {\n");
        fprintf(f, "      \"stage_index\": %zu,\n", i);
        fprintf(f, "      \"label\": ");
        json_write_string(f, s->label);
        fprintf(f, ",\n");
        if (s->fft_increment > 0) {
            fprintf(f, "      \"fft_increment\": %d,\n", s->fft_increment);
        } else {
            fprintf(f, "      \"fft_increment\": null,\n");
        }
        fprintf(f, "      \"expressions\": ");
        json_write_string(f, s->expressions_path);
        fprintf(f, ",\n");
        fprintf(f, "      \"log\": ");
        json_write_string(f, s->log_path);
        fprintf(f, ",\n");
        fprintf(f, "      \"expression_count\": %zu,\n", s->expression_count);
        fprintf(f, "      \"skipped_empty_batch\": %s,\n", s->skipped_empty_batch ? "true" : "false");
        fprintf(f, "      \"pfgw_exit_code\": %d,\n", s->pfgw_exit_code);
        fprintf(f, "      \"wall_seconds\": %.6f\n", s->wall_seconds);
        fprintf(f, "    }%s\n", (i + 1 == stages->len) ? "" : ",");
    }
    fprintf(f, "  ]\n");
    fprintf(f, "}\n");
    durable_fclose(f, path);
}

static bool is_prime_u32(uint32_t n) {
    if (n < 2) return false;
    if (n == 2) return true;
    if ((n & 1u) == 0) return false;
    for (uint32_t d = 3; (uint64_t)d * (uint64_t)d <= n; d += 2) {
        if (n % d == 0) return false;
    }
    return true;
}

static void compute_pn(mpz_t out, uint64_t n) {
    if (n == 0) {
        mpz_set_ui(out, 43);
        return;
    }
    validate_n_bound(n, "n");
    if (n > (uint64_t)ULONG_MAX - 1u) die("n too large for mpz_ui_pow_ui exponent");
    mpz_t pow100;
    mpz_init(pow100);
    mpz_ui_pow_ui(pow100, 100u, (unsigned long)(n + 1));
    mpz_sub_ui(pow100, pow100, 1u);
    mpz_divexact_ui(pow100, pow100, 99u);
    mpz_mul_ui(out, pow100, 42u);
    mpz_add_ui(out, out, 1u);
    mpz_clear(pow100);
}

static void advance_pn(mpz_t z) {
    mpz_mul_ui(z, z, 100u);
    mpz_sub_ui(z, z, 57u);
}

static uint64_t mul_mod_u64(uint64_t a, uint64_t b, uint64_t mod) {
    return (uint64_t)((__uint128_t)a * (__uint128_t)b % (__uint128_t)mod);
}

static uint32_t pow_mod_u32(uint32_t base, uint64_t exp, uint32_t mod) {
    uint64_t acc = 1u % mod;
    uint64_t x = base % mod;
    while (exp > 0) {
        if ((exp & 1u) != 0) acc = mul_mod_u64(acc, x, mod);
        x = mul_mod_u64(x, x, mod);
        exp >>= 1;
    }
    return (uint32_t)acc;
}

static uint32_t inv_mod_prime_u32(uint32_t a, uint32_t p) {
    return pow_mod_u32((uint32_t)(a % p), (uint64_t)p - 2u, p);
}

static uint32_t residue_pn_mod_prime(uint64_t n, uint32_t p) {
    if (p == 3u || p == 11u) die("residue formula called for p dividing 99");
    uint32_t pow100 = pow_mod_u32(100u, n + 1u, p);
    uint64_t numerator = ((uint64_t)pow100 + (uint64_t)p - 1u) % p;
    uint64_t repunit = mul_mod_u64(numerator, inv_mod_prime_u32(99u, p), p);
    uint64_t r = (1u + mul_mod_u64(42u % p, repunit, p)) % p;
    return (uint32_t)r;
}

static uint64_t sieve_candidate_count(uint32_t bound) {
    if (bound < 7u) return 0;
    return ((uint64_t)bound - UINT64_C(7)) / UINT64_C(2) + UINT64_C(1);
}

static sieve_t build_sieve(uint32_t bound, uint64_t n_start) {
    sieve_t s = {0};
    s.hash = FNV1A64_OFFSET_BASIS;

    size_t cap = 0;
    uint64_t candidate_count = sieve_candidate_count(bound);
    for (uint64_t i = 0; i < candidate_count; i++) {
        uint64_t p64 = UINT64_C(7) + UINT64_C(2) * i;
        uint32_t p = (uint32_t)p64;
        if (!is_prime_u32(p)) continue;
        if (p == 7u) continue;  /* P(n) == 1 mod 7 for all n because 42 == 0 mod 7 */
        if (p == 11u) continue; /* handled as the audited n == 5 mod 11 rule */
        if (s.len == cap) {
            size_t next = (cap == 0) ? 128 : cap * 2;
            sieve_prime_t *items = realloc(s.items, next * sizeof(*items));
            if (items == NULL) die_errno("realloc sieve");
            s.items = items;
            cap = next;
        }
        s.items[s.len].p = p;
        s.items[s.len].r = residue_pn_mod_prime(n_start, p);
        s.hash = fnv1a64_u64(s.hash, p);
        s.len++;
    }
    return s;
}

static void free_sieve(sieve_t *s) {
    free(s->items);
    s->items = NULL;
    s->len = 0;
    s->hash = 0;
}

static void advance_sieve(sieve_t *s) {
    for (size_t i = 0; i < s->len; i++) {
        uint64_t p = s->items[i].p;
        uint64_t r = s->items[i].r;
        s->items[i].r = (uint32_t)((UINT64_C(100) * r + p - (57u % p)) % p);
    }
}

static uint32_t modular_divisor(const sieve_t *s, const mpz_t candidate) {
    for (size_t i = 0; i < s->len; i++) {
        if (s->items[i].r == 0) {
            uint32_t p = s->items[i].p;
            if (mpz_cmp_ui(candidate, p) != 0) return p;
        }
    }
    return 0;
}

static void parent_dir_for_path(const char *path, char *dir, size_t dir_size) {
    if (path == NULL || path[0] == '\0') die("empty output path");
    const char *slash = strrchr(path, '/');
    if (slash == NULL) {
        checked_copy(dir, dir_size, ".");
        return;
    }
    size_t len = (slash == path) ? 1u : (size_t)(slash - path);
    if (len >= dir_size) die("parent directory path too long");
    memcpy(dir, path, len);
    dir[len] = '\0';
}

static void fsync_parent_dir(const char *path) {
    char dir[PATH_MAX];
    parent_dir_for_path(path, dir, sizeof(dir));
    int fd = open(dir, O_RDONLY | O_DIRECTORY);
    if (fd < 0) die_errno(dir);
    while (fsync(fd) != 0) {
        if (errno == EINTR) continue;
        int saved = errno;
        close(fd);
        errno = saved;
        die_errno(dir);
    }
    if (close(fd) != 0) die_errno(dir);
}

static void durable_sync_fd(int fd, const char *path) {
    while (fsync(fd) != 0) {
        if (errno == EINTR) continue;
        die_errno(path);
    }
}

static void durable_fclose(FILE *f, const char *path) {
    if (fflush(f) != 0) die_errno(path);
    durable_sync_fd(fileno(f), path);
    if (fclose(f) != 0) die_errno(path);
    fsync_parent_dir(path);
}

static void durable_sync_path(const char *path) {
    int fd = open(path, O_RDONLY);
    if (fd < 0) die_errno(path);
    durable_sync_fd(fd, path);
    if (close(fd) != 0) die_errno(path);
    fsync_parent_dir(path);
}

static void require_parentless_openable(const char *path) {
    char dir[PATH_MAX];
    parent_dir_for_path(path, dir, sizeof(dir));
    if (access(path, F_OK) == 0) {
        if (access(path, W_OK) != 0) die_errno(path);
        return;
    }
    if (errno != ENOENT) die_errno(path);
    if (access(dir, W_OK | X_OK) != 0) die_errno(dir);
}

static const char *prime_status(int rc) {
    if (rc == 2) return "PROVEN_PRIME";
    if (rc == 1) return "PRP";
    return "COMPOSITE";
}

static const char *backend_name(prp_backend_t backend) {
    return backend == PRP_BACKEND_FERMAT2 ? "fermat2" : "gmp";
}

static const char *test_status(prp_backend_t backend, int rc) {
    if (backend == PRP_BACKEND_FERMAT2 && rc > 0) return "PRP_BASE2";
    return prime_status(rc);
}

static const char *run_status_name(run_status_t status) {
    switch (status) {
        case RUN_COMPLETED:
            return "completed";
        case RUN_MAX_PRP_CALLS_REACHED:
            return "max_prp_calls_reached";
        case RUN_TIME_BUDGET_REACHED:
            return "time_budget_reached";
    }
    return "unknown";
}

static double elapsed_seconds_since(const struct timespec *start) {
    struct timespec now;
    if (clock_gettime(CLOCK_MONOTONIC, &now) != 0) die_errno("clock_gettime");
    return (double)(now.tv_sec - start->tv_sec) +
           (double)(now.tv_nsec - start->tv_nsec) / 1000000000.0;
}

static int run_prp_test(const mpz_t candidate, const config_t *cfg) {
    if (cfg->prp_backend == PRP_BACKEND_GMP) {
        return mpz_probab_prime_p(candidate, cfg->reps);
    }

    if (mpz_cmp_ui(candidate, 2u) < 0) return 0;

    mpz_t exp, rem;
    mpz_init(exp);
    mpz_init(rem);
    mpz_sub_ui(exp, candidate, 1u);
    mpz_set_ui(rem, 2u);
    mpz_powm(rem, rem, exp, candidate);
    int rc = (mpz_cmp_ui(rem, 1u) == 0) ? 1 : 0;
    mpz_clear(exp);
    mpz_clear(rem);
    return rc;
}

static void write_manifest(const char *path, const config_t *cfg, const sieve_t *s,
                           const stats_t *st, double wall_s, double cpu_s) {
    FILE *f = fopen(path, "w");
    if (f == NULL) die_errno(path);
    fprintf(f, "{\n");
    json_key_string(f, "program", PROGRAM_NAME, true);
    json_key_string(f, "sequence", "OEIS A110705", true);
    json_key_string(f, "status", run_status_name(st->run_status), true);
    json_key_string(f, "replay_status", st->replay_ok ? "ok" : "not_established", true);
    fprintf(f, "  \"mode\": ");
    json_write_string(f, cfg->sieve_only ? "sieve_only" :
                      (cfg->known_only ? "known_only_bfile_replay" : "exhaustive_interval_replay"));
    fprintf(f, ",\n");
    fprintf(f, "  \"n_start\": %" PRIu64 ",\n", cfg->n_start);
    fprintf(f, "  \"n_end\": %" PRIu64 ",\n", cfg->n_end);
    fprintf(f, "  \"max_supported_n\": %" PRIu64 ",\n", (uint64_t)A110705_MAX_SUPPORTED_N);
    fprintf(f, "  \"range_convention\": \"inclusive\",\n");
    fprintf(f, "  \"sieve_bound\": %u,\n", cfg->sieve_bound);
    fprintf(f, "  \"sieve_prime_count\": %zu,\n", s->len);
    fprintf(f, "  \"sieve_prime_basis_fnv1a64\": \"0x%016" PRIx64 "\",\n", s->hash);
    fprintf(f, "  \"prp_backend\": ");
    json_write_string(f, backend_name(cfg->prp_backend));
    fprintf(f, ",\n");
    fprintf(f, "  \"gmp_probab_prime_reps\": %d,\n", cfg->reps);
    fprintf(f, "  \"progress_every\": %" PRIu64 ",\n", cfg->progress_every);
    fprintf(f, "  \"sieve_only\": %s,\n", cfg->sieve_only ? "true" : "false");
    fprintf(f, "  \"max_prp_calls\": %" PRIu64 ",\n", cfg->max_prp_calls);
    fprintf(f, "  \"stop_after_seconds\": %.17g,\n", cfg->stop_after_seconds);
    fprintf(f, "  \"exhaustive_prp_for_survivors\": %s,\n",
            (!cfg->known_only && !cfg->sieve_only) ? "true" : "false");
    json_key_string(f, "bfile", cfg->bfile_path, true);
    json_key_string(f, "hits_tsv", cfg->hits_path, true);
    if (cfg->survivors_path == NULL) {
        fprintf(f, "  \"survivors_tsv\": null,\n");
    } else {
        json_key_string(f, "survivors_tsv", cfg->survivors_path, true);
    }
    if (cfg->pfgw_expressions_path == NULL) {
        fprintf(f, "  \"pfgw_expressions\": null,\n");
    } else {
        json_key_string(f, "pfgw_expressions", cfg->pfgw_expressions_path, true);
    }
    fprintf(f, "  \"candidate_count\": %" PRIu64 ",\n", st->candidates);
    fprintf(f, "  \"processed_any\": %s,\n", st->processed_any ? "true" : "false");
    if (st->processed_any) {
        fprintf(f, "  \"last_n_processed\": %" PRIu64 ",\n", st->last_n_processed);
    } else {
        fprintf(f, "  \"last_n_processed\": null,\n");
    }
    fprintf(f, "  \"structural_reject_count\": %" PRIu64 ",\n", st->structural_rejects);
    fprintf(f, "  \"modular_reject_count\": %" PRIu64 ",\n", st->modular_rejects);
    fprintf(f, "  \"survivor_count\": %" PRIu64 ",\n", st->survivors);
    fprintf(f, "  \"prp_call_count\": %" PRIu64 ",\n", st->prp_calls);
    fprintf(f, "  \"prp_or_prime_hit_count\": %" PRIu64 ",\n", st->hit_count);
    fprintf(f, "  \"prp_hit_count\": %" PRIu64 ",\n", st->prp_hits);
    fprintf(f, "  \"proven_prime_hit_count\": %" PRIu64 ",\n", st->proven_prime_hits);
    fprintf(f, "  \"known_bfile_terms_in_range\": %" PRIu64 ",\n", st->known_in_range);
    fprintf(f, "  \"known_terms_survived_sieve\": %" PRIu64 ",\n", st->known_survived);
    fprintf(f, "  \"known_terms_prp_or_prime\": %" PRIu64 ",\n", st->known_prp);
    fprintf(f, "  \"missed_known_terms\": %" PRIu64 ",\n", st->missed_known);
    fprintf(f, "  \"extra_hits_not_in_bfile\": %" PRIu64 ",\n", st->extra_hits);
    fprintf(f, "  \"known_terms_sieve_survival_ok\": %s,\n",
            (st->run_status == RUN_COMPLETED &&
             st->known_survived == st->known_in_range &&
             st->missed_known == 0) ? "true" : "false");
    fprintf(f, "  \"known_bfile_replay_ok\": %s,\n",
            (st->run_status == RUN_COMPLETED &&
             st->known_survived == st->known_in_range &&
             st->known_prp == st->known_in_range &&
             st->missed_known == 0) ? "true" : "false");
    fprintf(f, "  \"exhaustive_interval_replay_ok\": %s,\n",
            (!cfg->known_only && !cfg->sieve_only && st->run_status == RUN_COMPLETED && st->replay_ok) ? "true" : "false");
    fprintf(f, "  \"checksum_kind\": \"fnv1a64_decimal_or_stream\",\n");
    fprintf(f, "  \"start_value_fnv1a64_decimal\": \"0x%016" PRIx64 "\",\n", st->start_fnv64);
    json_key_string(f, "end_value_semantics",
                    "last fully processed candidate; null when processed_any is false", true);
    if (st->processed_any) {
        fprintf(f, "  \"end_value_fnv1a64_decimal\": \"0x%016" PRIx64 "\",\n", st->end_fnv64);
    } else {
        fprintf(f, "  \"end_value_fnv1a64_decimal\": null,\n");
    }
    fprintf(f, "  \"hit_stream_fnv1a64\": \"0x%016" PRIx64 "\",\n", st->hit_stream_fnv64);
    fprintf(f, "  \"wall_seconds\": %.6f,\n", wall_s);
    fprintf(f, "  \"cpu_seconds\": %.6f\n", cpu_s);
    fprintf(f, "}\n");
    durable_fclose(f, path);
}

static int self_test(void) {
    static const uint64_t known[] = {0, 1, 2, 3, 4, 7, 17, 24, 59, 199};
    uint64_t max_sieve_candidates = sieve_candidate_count(UINT32_MAX);
    if (max_sieve_candidates != UINT64_C(2147483645) ||
        UINT64_C(7) + UINT64_C(2) * (max_sieve_candidates - UINT64_C(1)) !=
            (uint64_t)UINT32_MAX) {
        fprintf(stderr, "self-test failed: sieve iteration width/endpoint\n");
        return EXIT_FAILURE;
    }
    mpz_t z, direct;
    mpz_init_set_ui(z, 43u);
    mpz_init(direct);

    for (uint64_t n = 0; n <= 250; n++) {
        compute_pn(direct, n);
        if (mpz_cmp(z, direct) != 0) {
            fprintf(stderr, "self-test failed: recurrence/formula mismatch at n=%" PRIu64 "\n", n);
            return EXIT_FAILURE;
        }
        uint32_t r11 = (uint32_t)mpz_fdiv_ui(z, 11u);
        if ((n % 11u == 5u) != (r11 == 0u)) {
            fprintf(stderr, "self-test failed: mod-11 rule mismatch at n=%" PRIu64 "\n", n);
            return EXIT_FAILURE;
        }
        advance_pn(z);
    }

    mpz_set_ui(z, 43u);
    size_t ki = 0;
    for (uint64_t n = 0; n <= 199; n++) {
        int rc = mpz_probab_prime_p(z, DEFAULT_REPS);
        bool expected = (ki < sizeof(known) / sizeof(known[0]) && known[ki] == n);
        if (expected) ki++;
        if ((rc > 0) != expected) {
            fprintf(stderr, "self-test failed: first-term replay mismatch at n=%" PRIu64 "\n", n);
            return EXIT_FAILURE;
        }
        advance_pn(z);
    }

    static const uint32_t residue_primes[] = {7, 13, 17, 19, 37, 97, 101};
    for (uint64_t n = 0; n <= 40; n++) {
        compute_pn(direct, n);
        for (size_t i = 0; i < sizeof(residue_primes) / sizeof(residue_primes[0]); i++) {
            uint32_t p = residue_primes[i];
            uint32_t expected = (uint32_t)mpz_fdiv_ui(direct, p);
            uint32_t got = residue_pn_mod_prime(n, p);
            if (got != expected) {
                fprintf(stderr, "self-test failed: residue mismatch at n=%" PRIu64 ", p=%" PRIu32 "\n",
                        n, p);
                return EXIT_FAILURE;
            }
        }
    }

    mpz_clear(z);
    mpz_clear(direct);

    survivor_vec_t survivors = {0};
    survivors_push(&survivors, 10000, false);
    survivors_push(&survivors, 10001, false);
    survivors_push(&survivors, 10002, false);
    survivors_push(&survivors, 10003, false);
    survivors_push(&survivors, 10004, false);
    survivors_push(&survivors, 10005, false);
    survivors_push(&survivors, 10006, false);
    survivors_push(&survivors, 10007, false);
    survivors_push(&survivors, 10008, false);
    survivors_push(&survivors, 10009, false);
    survivors_push(&survivors, 10010, false);
    survivors_push(&survivors, 10011, false);
    survivors_push(&survivors, 10012, false);
    survivors_push(&survivors, 10013, false);
    survivors_push(&survivors, 10014, false);
    survivors_push(&survivors, 10015, false);
    survivors_push(&survivors, 10016, false);
    survivors_push(&survivors, 10017, false);
    survivors_push(&survivors, 10018, false);
    survivors_push(&survivors, 10019, false);
    survivors_push(&survivors, 10020, false);
    survivors_push(&survivors, 10021, false);
    survivors_push(&survivors, 10022, false);
    survivors_push(&survivors, 10023, false);
    survivors_push(&survivors, 10024, false);
    survivors_push(&survivors, 10025, false);
    survivors_push(&survivors, 10026, false);
    char log_path[PATH_MAX];
    if (snprintf(log_path, sizeof(log_path), "/tmp/a110705_parser_selftest_XXXXXX") >=
        (int)sizeof(log_path)) {
        die("self-test path too long");
    }
    int log_fd = mkstemp(log_path);
    if (log_fd < 0) die_errno("mkstemp");
    FILE *log = fdopen(log_fd, "w");
    if (log == NULL) {
        close(log_fd);
        unlink(log_path);
        die_errno("fdopen");
    }
    fprintf(log,
            "1+(100^(1+10000)-1)*42/99 is composite: RES64: [ABCDEF1234567890] (1.0s+0.0s)\n"
            "1+(100^(1+10001)-1)*42/99 ERROR DURING PROCESSING! (2.0s+0.0s)\n"
            "1+(100^(1+99999)-1)*42/99 is composite: RES64: [1111111111111111] (1.0s+0.0s)\n"
            "1+(100^(1+10002)-1)*42/99 is Fermat-PRP! (3.0s+0.0s)\r\n"
            "1+(100^(1+10003)-1)*42/99 is prime! (4.0s+0.0s)\n"
            "1+(100^(1+10004)-1)*42/99 is trivially prime!: 43\n"
            "1+(100^(1+10005)-1)*42/99 is composite\n"
            "1+(100^(1+10006)-1)*42/99 is PRP! (5.0s+0.0s)\n"
            "1+(100^(1+10007)-1)*42/99 is composite: RES64: [BBBBBBBBBBBBBBBB]\n"
            "1+(100^(1+10008)-1)*42/99 has no supported PFGW verdict\n"
            "1+(100^(1+10009)-1)*42/99 is Lucas PRP!\n"
            "1+(100^(1+10010)-1)*42/99 is prime!\n"
            "  1+(100^(1+10011)-1)*42/99 has no supported indented verdict\n"
            "1+(100^(1+10012)-1)*42/99 is composite: RES64: [CCCCCCCCCCCCCCCC]\n"
            "1+(100^(1+10012)-1)*42/99 is composite: RES64: [DDDDDDDDDDDDDDDD]\n"
            "1+(100^(1+10013)-1)*42/99 is composite: RES64: [EEEEEEEEEEEEEEEE]\n"
            "1+(100^(1+10013)-1)*42/99 is PRP! (6.0s+0.0s)\n"
            "1+(100^(1+10014)-1)*42/99 is not PRP! (7.0s+0.0s)\n"
            "1+(100^(1+10015)-1)*42/99 is probable non-PRP!\n"
            "1+(100^(1+10016)-1)*42/99 is maybe PRP-like!\n"
            "1+(100^(1+10017)-1)*42/99 is Lucas-PRP!\n"
            "1+(100^(1+10018)-1)*42/99 is 3-PRP! (8.0s+0.0s)\n"
            "1+(100^(1+10019)-1)*42/99 is PRP! actually composite\n"
            "1+(100^(1+10020)-1)*42/99 is PRP! (1.0s+0.0s) trailing\n"
            "1+(100^(1+10021)-1)*42/99 is prime! not certified\n"
            "1+(100^(1+10022)-1)*42/99 is composite trailing\n"
            "1+(100^(1+10023)-1)*42/99 is composite: RES64: [ABCDEF] trailing\n"
            "1+(100^(1+10024)-1)*42/99 is trivially prime!: 43 trailing\n"
            "1+(100^(1+10025)-1)*42/99 is PRP! (nans+0.0s)\n"
            "diagnostic: 1+(100^(1+10026)-1)*42/99 is PRP!\n");
    if (fclose(log) != 0) die_errno(log_path);
    uint64_t unexpected = 0;
    uint64_t malformed = 0;
    size_t parsed = parse_pfgw_log(log_path, &survivors, 0, &unexpected, &malformed);
    unlink(log_path);
    if (parsed != 15 || unexpected != 1 || malformed != 12 ||
        survivors.items[0].status != PFGW_STATUS_COMPOSITE ||
        strcmp(survivors.items[0].res64, "ABCDEF1234567890") != 0 ||
        survivors.items[1].status != PFGW_STATUS_MISSING ||
        !survivors.items[1].pfgw_error_seen ||
        survivors.items[2].status != PFGW_STATUS_PRP ||
        survivors.items[3].status != PFGW_STATUS_PROVEN_PRIME ||
        survivors.items[4].status != PFGW_STATUS_TRIVIAL_PRIME ||
        survivors.items[5].status != PFGW_STATUS_COMPOSITE ||
        survivors.items[6].status != PFGW_STATUS_PRP ||
        strcmp(survivors.items[6].label, "PRP") != 0 ||
        survivors.items[7].status != PFGW_STATUS_COMPOSITE ||
        strcmp(survivors.items[7].res64, "BBBBBBBBBBBBBBBB") != 0 ||
        survivors.items[8].status != PFGW_STATUS_MISSING ||
        survivors.items[9].status != PFGW_STATUS_PRP ||
        strcmp(survivors.items[9].label, "Lucas PRP") != 0 ||
        survivors.items[10].status != PFGW_STATUS_PROVEN_PRIME ||
        survivors.items[11].status != PFGW_STATUS_MISSING ||
        survivors.items[12].status != PFGW_STATUS_COMPOSITE ||
        !survivors.items[12].res64_conflict_seen ||
        survivors.items[13].status != PFGW_STATUS_COMPOSITE ||
        !survivors.items[13].status_conflict_seen ||
        survivors.items[14].status != PFGW_STATUS_MISSING ||
        survivors.items[15].status != PFGW_STATUS_MISSING ||
        survivors.items[16].status != PFGW_STATUS_MISSING ||
        survivors.items[17].status != PFGW_STATUS_PRP ||
        strcmp(survivors.items[17].label, "Lucas-PRP") != 0 ||
        survivors.items[18].status != PFGW_STATUS_PRP ||
        strcmp(survivors.items[18].label, "3-PRP") != 0 ||
        survivors.items[18].test_seconds != 8.0 ||
        survivors.items[19].status != PFGW_STATUS_MISSING ||
        survivors.items[20].status != PFGW_STATUS_MISSING ||
        survivors.items[21].status != PFGW_STATUS_MISSING ||
        survivors.items[22].status != PFGW_STATUS_MISSING ||
        survivors.items[23].status != PFGW_STATUS_MISSING ||
        survivors.items[24].status != PFGW_STATUS_MISSING ||
        survivors.items[25].status != PFGW_STATUS_MISSING ||
        survivors.items[26].status != PFGW_STATUS_MISSING) {
        fprintf(stderr, "self-test failed: PFGW parser regression\n");
        survivors_free(&survivors);
        return EXIT_FAILURE;
    }
    survivors_free(&survivors);

    printf("self-test ok\n");
    return EXIT_SUCCESS;
}

static int run_search(const config_t *cfg) {
    u64_vec_t bterms = read_bfile(cfg->bfile_path);
    sieve_t sieve = build_sieve(cfg->sieve_bound, cfg->n_start);
    stats_t st;
    memset(&st, 0, sizeof(st));
    st.hit_stream_fnv64 = FNV1A64_OFFSET_BASIS;
    st.run_status = RUN_COMPLETED;

    require_parentless_openable(cfg->hits_path);
    FILE *hits = fopen(cfg->hits_path, "w");
    if (hits == NULL) die_errno(cfg->hits_path);
    fprintf(hits, "n\tstatus\ttest_result\tdigits\tcandidate_fnv1a64_decimal\n");
    fflush(hits);

    FILE *survivors_out = NULL;
    if (cfg->survivors_path != NULL) {
        require_parentless_openable(cfg->survivors_path);
        survivors_out = fopen(cfg->survivors_path, "w");
        if (survivors_out == NULL) die_errno(cfg->survivors_path);
        fprintf(survivors_out, "n\tknown_bfile_term\n");
    }

    FILE *pfgw_out = NULL;
    if (cfg->pfgw_expressions_path != NULL) {
        require_parentless_openable(cfg->pfgw_expressions_path);
        pfgw_out = fopen(cfg->pfgw_expressions_path, "w");
        if (pfgw_out == NULL) die_errno(cfg->pfgw_expressions_path);
    }

    mpz_t candidate;
    mpz_init(candidate);
    compute_pn(candidate, cfg->n_start);
    st.start_fnv64 = mpz_decimal_fnv64(candidate);

    const clock_t cpu0 = clock();
    struct timespec wall0;
    if (clock_gettime(CLOCK_MONOTONIC, &wall0) != 0) die_errno("clock_gettime");

    for (uint64_t n = cfg->n_start; n <= cfg->n_end; n++) {
        if (cfg->stop_after_seconds > 0.0 &&
            elapsed_seconds_since(&wall0) >= cfg->stop_after_seconds) {
            st.run_status = RUN_TIME_BUDGET_REACHED;
            break;
        }

        bool known = vec_contains(&bterms, n);

        bool rejected = false;
        if (n % 11u == 5u) {
            st.structural_rejects++;
            rejected = true;
        }

        if (!rejected) {
            uint32_t div = modular_divisor(&sieve, candidate);
            if (div != 0) {
                st.modular_rejects++;
                rejected = true;
            }
        }

        bool should_prp = !rejected &&
                          !cfg->sieve_only &&
                          (!cfg->known_only || known);
        if (should_prp &&
            cfg->max_prp_calls != 0 &&
            st.prp_calls >= cfg->max_prp_calls) {
            st.run_status = RUN_MAX_PRP_CALLS_REACHED;
            break;
        }

        /*
         * Commit per-candidate telemetry only after every precondition for
         * completing this candidate has passed.  A candidate that merely
         * triggers a PRP-budget stop is not a processed candidate.
         */
        st.candidates++;
        if (known) st.known_in_range++;

        if (!rejected) {
            st.survivors++;
            if (known) st.known_survived++;
            if (survivors_out != NULL) {
                fprintf(survivors_out, "%" PRIu64 "\t%s\n", n, known ? "true" : "false");
            }
            if (pfgw_out != NULL) {
                fprintf(pfgw_out, "1+(100^(1+%" PRIu64 ")-1)*42/99\n", n);
            }
            if (should_prp) {
                st.prp_calls++;
                int rc = run_prp_test(candidate, cfg);
                if (rc > 0) {
                    st.hit_count++;
                    if (rc == 2) st.proven_prime_hits++;
                    if (rc == 1) st.prp_hits++;
                    if (known) {
                        st.known_prp++;
                    } else {
                        st.extra_hits++;
                    }
                    uint64_t h = mpz_decimal_fnv64(candidate);
                    size_t digits = mpz_sizeinbase(candidate, 10);
                    fprintf(hits, "%" PRIu64 "\t%s\t%d\t%zu\t0x%016" PRIx64 "\n",
                            n, test_status(cfg->prp_backend, rc), rc, digits, h);
                    fflush(hits);
                    st.hit_stream_fnv64 = fnv1a64_u64(st.hit_stream_fnv64, n);
                    st.hit_stream_fnv64 = fnv1a64_u64(st.hit_stream_fnv64, (uint64_t)rc);
                    st.hit_stream_fnv64 = fnv1a64_u64(st.hit_stream_fnv64, h);
                } else if (known) {
                    st.missed_known++;
                }
            } else if (known && !cfg->sieve_only) {
                st.missed_known++;
            }
        } else if (known) {
            st.missed_known++;
        }

        st.last_n_processed = n;
        st.processed_any = true;

        if (n == cfg->n_end) break;
        advance_pn(candidate);
        advance_sieve(&sieve);

        if (cfg->progress_every != 0 &&
            st.candidates % cfg->progress_every == 0) {
            fprintf(stderr,
                    "progress n=%" PRIu64 " candidates=%" PRIu64
                    " survivors=%" PRIu64 " prp_calls=%" PRIu64
                    " hits=%" PRIu64 "\n",
                    n, st.candidates, st.survivors, st.prp_calls, st.hit_count);
            fflush(stderr);
        }
    }

    if (st.processed_any) {
        st.end_fnv64 = (st.run_status == RUN_COMPLETED)
                           ? mpz_decimal_fnv64(candidate)
                           : previous_pn_decimal_fnv64(candidate);
    }

    durable_fclose(hits, cfg->hits_path);
    if (survivors_out != NULL) durable_fclose(survivors_out, cfg->survivors_path);
    if (pfgw_out != NULL) durable_fclose(pfgw_out, cfg->pfgw_expressions_path);

    const clock_t cpu1 = clock();
    struct timespec wall1;
    if (clock_gettime(CLOCK_MONOTONIC, &wall1) != 0) die_errno("clock_gettime");
    double cpu_s = (double)(cpu1 - cpu0) / (double)CLOCKS_PER_SEC;
    double wall_s = (double)(wall1.tv_sec - wall0.tv_sec) +
                    (double)(wall1.tv_nsec - wall0.tv_nsec) / 1000000000.0;

    uint64_t expected_in_range = 0;
    for (size_t i = 0; i < bterms.len; i++) {
        if (bterms.n[i] >= cfg->n_start && bterms.n[i] <= cfg->n_end) expected_in_range++;
    }
    bool known_replay_ok = (st.known_in_range == expected_in_range &&
                            st.known_survived == expected_in_range &&
                            st.known_prp == expected_in_range &&
                            st.missed_known == 0);
    st.replay_ok = (st.run_status == RUN_COMPLETED) &&
                   (cfg->known_only ? known_replay_ok :
                    (!cfg->sieve_only && known_replay_ok && st.extra_hits == 0));

    write_manifest(cfg->manifest_path, cfg, &sieve, &st, wall_s, cpu_s);

    printf("%s status=%s mode=%s n=[%" PRIu64 ",%" PRIu64 "] sieve_bound=%u\n",
           PROGRAM_NAME, run_status_name(st.run_status),
           cfg->sieve_only ? "sieve-only" : (cfg->known_only ? "known-only" : "exhaustive"),
           cfg->n_start, cfg->n_end, cfg->sieve_bound);
    printf("candidates=%" PRIu64 " structural_rejects=%" PRIu64
           " modular_rejects=%" PRIu64 " survivors=%" PRIu64
           " prp_calls=%" PRIu64 " hits=%" PRIu64 "\n",
           st.candidates, st.structural_rejects, st.modular_rejects,
           st.survivors, st.prp_calls, st.hit_count);
    const char *replay_label = "FAIL";
    if (cfg->sieve_only) {
        replay_label = "N/A (sieve only)";
    } else if (st.run_status != RUN_COMPLETED) {
        replay_label = "N/A (partial run)";
    } else if (st.replay_ok) {
        replay_label = "OK";
    }

    printf("known_in_range=%" PRIu64 " known_survived=%" PRIu64
           " known_prp_or_prime=%" PRIu64 " missed=%" PRIu64
           " extra=%" PRIu64 " replay=%s%s\n",
           st.known_in_range, st.known_survived, st.known_prp,
           st.missed_known, st.extra_hits, replay_label,
           cfg->known_only ? " (known terms only)" : "");
    if (st.processed_any) {
        printf("last_n_processed=%" PRIu64, st.last_n_processed);
    } else {
        printf("last_n_processed=null");
    }
    printf(" processed_any=%s wall_seconds=%.6f cpu_seconds=%.6f hits=%s manifest=%s\n",
           st.processed_any ? "true" : "false", wall_s, cpu_s,
           cfg->hits_path, cfg->manifest_path);

    mpz_clear(candidate);
    free_sieve(&sieve);
    vec_free(&bterms);
    if (st.run_status != RUN_COMPLETED) return EXIT_SUCCESS;
    if (cfg->sieve_only) return EXIT_SUCCESS;
    return st.replay_ok ? EXIT_SUCCESS : EXIT_FAILURE;
}

static bool accepted_pfgw_exit(int rc) {
    /*
     * PFGW 4.1.8 on the target workflow has been observed to use 0, 1, and 2
     * for ordinary completed batches with parsed verdicts. The raw code is
     * still preserved per stage; interval completeness is decided only from
     * parsed survivor status and anomaly counters.
     */
    return rc == 0 || rc == 1 || rc == 2;
}

static int run_campaign(const config_t *cfg) {
    char generator_hits[PATH_MAX];
    char generator_manifest[PATH_MAX];
    char survivors_path[PATH_MAX];
    char initial_expr[PATH_MAX];
    char initial_log[PATH_MAX];
    char final_results[PATH_MAX];
    char final_manifest[PATH_MAX];

    checked_path(generator_hits, sizeof(generator_hits), cfg->prefix, "_generator_hits.tsv");
    checked_path(generator_manifest, sizeof(generator_manifest), cfg->prefix, "_generator_manifest.json");
    checked_path(survivors_path, sizeof(survivors_path), cfg->prefix, "_survivors.tsv");
    checked_path(initial_expr, sizeof(initial_expr), cfg->prefix, "_initial.txt");
    checked_path(initial_log, sizeof(initial_log), cfg->prefix, "_initial.log");
    checked_path(final_results, sizeof(final_results), cfg->prefix, "_results.tsv");
    checked_path(final_manifest, sizeof(final_manifest), cfg->prefix, "_manifest.json");

    config_t gen = *cfg;
    gen.sieve_only = true;
    gen.pfgw_campaign = false;
    gen.known_only = false;
    gen.hits_path = generator_hits;
    gen.manifest_path = generator_manifest;
    gen.survivors_path = survivors_path;
    gen.pfgw_expressions_path = initial_expr;
    gen.progress_every = 0;
    gen.max_prp_calls = 0;
    gen.stop_after_seconds = 0.0;

    int gen_rc = run_search(&gen);
    if (gen_rc != EXIT_SUCCESS) return gen_rc;

    survivor_vec_t survivors = read_survivors_tsv(survivors_path);
    stage_vec_t stages = {0};
    uint64_t unexpected = 0;
    uint64_t malformed = 0;

    pfgw_stage_t stage;
    memset(&stage, 0, sizeof(stage));
    checked_copy(stage.expressions_path, sizeof(stage.expressions_path), initial_expr);
    checked_copy(stage.log_path, sizeof(stage.log_path), initial_log);
    checked_copy(stage.label, sizeof(stage.label), "initial");
    stage.fft_increment = 0;
    stage.expression_count = survivors.len;
    if (stage.expression_count == 0) {
        stage.skipped_empty_batch = true;
        require_parentless_openable(stage.log_path);
        FILE *empty = fopen(stage.log_path, "w");
        if (empty == NULL) die_errno(stage.log_path);
        durable_fclose(empty, stage.log_path);
    } else {
        stage.pfgw_exit_code = run_pfgw_external(cfg->pfgw_path, stage.expressions_path,
                                                 stage.log_path, 0, &stage.wall_seconds);
        if (!accepted_pfgw_exit(stage.pfgw_exit_code)) die("unexpected PFGW exit code");
        (void)parse_pfgw_log(stage.log_path, &survivors, 0, &unexpected, &malformed);
    }
    stages_push(&stages, &stage);

    for (size_t ri = 0; ri < cfg->retry_a_len; ri++) {
        uint64_t missing, composite, prp, proven, trivial;
        campaign_counts(&survivors, &missing, &composite, &prp, &proven, &trivial);
        if (missing == 0) break;

        char suffix[64];
        if (snprintf(suffix, sizeof(suffix), "_missing_a%d.txt", cfg->retry_a[ri]) >= (int)sizeof(suffix)) {
            die("retry suffix too long");
        }
        char retry_expr[PATH_MAX];
        char retry_log[PATH_MAX];
        checked_path(retry_expr, sizeof(retry_expr), cfg->prefix, suffix);
        if (snprintf(suffix, sizeof(suffix), "_missing_a%d.log", cfg->retry_a[ri]) >= (int)sizeof(suffix)) {
            die("retry suffix too long");
        }
        checked_path(retry_log, sizeof(retry_log), cfg->prefix, suffix);

        pfgw_stage_t retry;
        memset(&retry, 0, sizeof(retry));
        checked_copy(retry.expressions_path, sizeof(retry.expressions_path), retry_expr);
        checked_copy(retry.log_path, sizeof(retry.log_path), retry_log);
        if (snprintf(retry.label, sizeof(retry.label), "retry_a%d", cfg->retry_a[ri]) >= (int)sizeof(retry.label)) {
            die("retry label too long");
        }
        retry.fft_increment = cfg->retry_a[ri];
        retry.expression_count = write_expression_batch(retry.expressions_path, &survivors, true);
        if (retry.expression_count == 0) {
            retry.skipped_empty_batch = true;
            require_parentless_openable(retry.log_path);
            FILE *empty = fopen(retry.log_path, "w");
            if (empty == NULL) die_errno(retry.log_path);
            durable_fclose(empty, retry.log_path);
        } else {
            retry.pfgw_exit_code = run_pfgw_external(cfg->pfgw_path, retry.expressions_path,
                                                     retry.log_path, retry.fft_increment,
                                                     &retry.wall_seconds);
            if (!accepted_pfgw_exit(retry.pfgw_exit_code)) die("unexpected PFGW retry exit code");
            (void)parse_pfgw_log(retry.log_path, &survivors, (int)(stages.len), &unexpected, &malformed);
        }
        stages_push(&stages, &retry);
    }

    write_campaign_results(final_results, &survivors);
    write_campaign_manifest(final_manifest, cfg, generator_manifest, survivors_path,
                            final_results, &survivors, &stages, unexpected, malformed);

    uint64_t missing, composite, prp, proven, trivial;
    campaign_counts(&survivors, &missing, &composite, &prp, &proven, &trivial);
    uint64_t pfgw_errors, res64_conflicts, status_conflicts;
    campaign_error_counts(&survivors, &pfgw_errors, &res64_conflicts, &status_conflicts);
    printf("%s pfgw-campaign n=[%" PRIu64 ",%" PRIu64 "] sieve_bound=%u\n",
           PROGRAM_NAME, cfg->n_start, cfg->n_end, cfg->sieve_bound);
    printf("survivors=%zu composite=%" PRIu64 " prp=%" PRIu64
           " proven=%" PRIu64 " trivial=%" PRIu64
           " missing=%" PRIu64 " unexpected=%" PRIu64 " malformed=%" PRIu64
           " pfgw_errors=%" PRIu64 " res64_conflicts=%" PRIu64
           " status_conflicts=%" PRIu64 "\n",
           survivors.len, composite, prp, proven, trivial, missing, unexpected, malformed,
           pfgw_errors, res64_conflicts, status_conflicts);
    printf("results=%s manifest=%s external_pfgw=%s stages=%zu\n",
           final_results, final_manifest, cfg->pfgw_path, stages.len);

    uint64_t hit_count = prp + proven + trivial;
    bool verifier_conflict_free = (res64_conflicts == 0 && status_conflicts == 0);
    bool verifier_anomaly_free = (unexpected == 0 && malformed == 0);

    int rc = EXIT_SUCCESS;
    if (!verifier_conflict_free || !verifier_anomaly_free) {
        rc = EXIT_FAILURE;
    } else if (missing != 0) {
        rc = EXIT_FAILURE;
    } else if (hit_count > 0) {
        rc = 2;
    }

    stages_free(&stages);
    survivors_free(&survivors);
    return rc;
}

int main(int argc, char **argv) {
    config_t cfg = parse_args(argc, argv);
    if (cfg.self_test) return self_test();
    if (cfg.pfgw_campaign) return run_campaign(&cfg);
    return run_search(&cfg);
}
