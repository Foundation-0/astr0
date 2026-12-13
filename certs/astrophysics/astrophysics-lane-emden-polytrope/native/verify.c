#define _POSIX_C_SOURCE 200809L

#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>
#endif

/* Only bounded, internally generated rows enter these kernels. See README.md. */
enum { ROWS = 128, BATCHES = 512, TRIALS = 9, REPEATS = 32768 };
enum { P, Q, S0, D0, S5, D5, K, AK, NEXT, NUM, DEN, UNIT, OMEGA, THERMAL, INPUTS };
enum { ZERO, FIVE, SERIES, BINDING, VIRIAL, ENERGY, ENERGY_SIGN, STABILITY, OUTPUTS };
typedef struct { int64_t v[INPUTS][ROWS]; } batch;
typedef struct { int64_t v[OUTPUTS][ROWS]; } results;
typedef void (*kernel)(const batch *, results *, size_t);
typedef struct { const char *name; kernel run; } engine;

static int64_t signum(int64_t x)
{
    return (x > 0) - (x < 0);
}

static void scalar_range(const batch *in, results *out, size_t i, size_t end)
{
    for (; i < end; ++i) {
        const int64_t p = in->v[P][i], q = in->v[Q][i];
        const int64_t k = in->v[K][i];
        const int64_t a = in->v[NUM][i], b = in->v[DEN][i], t = in->v[UNIT][i];
        const int64_t w = in->v[OMEGA][i], u = in->v[THERMAL][i];
        out->v[ZERO][i] = in->v[D0][i] + 2 * in->v[S0][i] + 3 * q * q;
        out->v[FIVE][i] = q * q * in->v[D5][i]
            + 2 * (p * p + 3 * q * q) * in->v[S5][i] + 9 * q * q * q * q;
        out->v[SERIES][i] = in->v[AK][i] + (2*k + 2) * (2*k + 3) * in->v[NEXT][i];
        out->v[BINDING][i] = w + 3 * b * t;
        out->v[VIRIAL][i] = 3 * b * u + a * w;
        out->v[ENERGY][i] = u + w - (a - 3*b) * t;
        out->v[ENERGY_SIGN][i] = signum(u + w);
        out->v[STABILITY][i] = signum(3 * (a + b) - 4 * a);
    }
}

static void scalar(const batch *in, results *out, size_t count)
{
    scalar_range(in, out, 0, count);
}

#if defined(__x86_64__) || defined(__i386__)
#define LANES 4
#include "vector.h"
#undef LANES
#define LANES 8
#include "vector.h"
#undef LANES
#endif

/* Available engines are ordered by preference. The last is the dispatch choice. */
static size_t dispatch(engine list[3])
{
    size_t n = 0;
    list[n++] = (engine){"scalar", scalar};
#if defined(__x86_64__) || defined(__i386__)
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        list[n++] = (engine){"avx2", avx2};
    if (__builtin_cpu_supports("avx512f"))
        list[n++] = (engine){"avx512f", avx512f};
#endif
    return n;
}

/* Include the centre, large denominators, both endpoint indices and near ties. */
static void generate(batch *in, size_t base)
{
    for (size_t i = 0; i < ROWS; ++i) {
        const int64_t j = (int64_t)(base + i);
        const int64_t p = 7919 * j % 8192, q = 8191 - 3571 * j % 8191;
        const int64_t k = j % 16;
        const int64_t magnitude = 1 + 524287 * j % (INT64_C(1) << 29);
        const int64_t signed_scale = k % 2 == 0 ? magnitude : -magnitude;
        int64_t coeff = signed_scale;
        for (int64_t f = 2*k + 3; f > 2*k + 1; --f)
            coeff *= f;
        in->v[P][i] = p;
        in->v[Q][i] = q;
        in->v[S0][i] = -q*q;
        in->v[D0][i] = -q*q;
        in->v[S5][i] = -q*q;
        in->v[D5][i] = 2*p*p - 3*q*q;
        in->v[K][i] = k;
        in->v[AK][i] = coeff;
        in->v[NEXT][i] = -signed_scale;

        const int64_t b = 1 + (j * 883) % 32767;
        int64_t a = (j * 7703) % (5*b);
        switch ((j / 16 + j) % 12) {
            case 0: a = 0; break;
            case 1: a = b; break;
            case 2: a = 3*b - 1; break;
            case 3: a = 3*b; break;
            case 4: a = 3*b + 1; break;
            case 5: a = 5*b - 1; break;
            default: break;
        }
        const int64_t t = 1 + j * 2017 % 8191;
        in->v[NUM][i] = a;
        in->v[DEN][i] = b;
        in->v[UNIT][i] = t;
        in->v[OMEGA][i] = -3 * b * t;
        in->v[THERMAL][i] = a * t;
    }
}

/* Recover the residuals from errors in individual analytic values. */
static void oracle(const batch *in, results *expected, size_t count, int fault)
{
    memset(expected, 0xa5, sizeof(*expected));
    for (size_t i = 0; i < count; ++i) {
        const int64_t x = in->v[P][i] * in->v[P][i];
        const int64_t y = in->v[Q][i] * in->v[Q][i];
        const int64_t k = in->v[K][i];
        const int64_t a = in->v[NUM][i], b = in->v[DEN][i];
        const int64_t w = in->v[OMEGA][i], u = in->v[THERMAL][i];
        const int64_t du = u - a * in->v[UNIT][i];
        const int64_t dw = w + b * (3 * in->v[UNIT][i]);
        expected->v[ZERO][i] = (in->v[D0][i] + y) + 2 * (in->v[S0][i] + y);
        expected->v[FIVE][i] = (in->v[D5][i] - (2*x - 3*y)) * y
            + (in->v[S5][i] + y) * (2*x + 6*y);
        expected->v[SERIES][i] = in->v[AK][i] + (4*k*k + 10*k + 6)*in->v[NEXT][i];
        expected->v[BINDING][i] = dw;
        expected->v[VIRIAL][i] = a*dw + 3*b*du;
        expected->v[ENERGY][i] = du + dw;
        expected->v[ENERGY_SIGN][i] = u < -w ? -1 : u > -w;
        expected->v[STABILITY][i] = a < 3*b ? 1 : -(a > 3*b);

        int invalid = 0;
        for (size_t f = 0; f < ENERGY_SIGN; ++f)
            invalid |= expected->v[f][i] != 0;
        if (invalid != ((int)i == fault) ||
            (!invalid && expected->v[STABILITY][i] != -expected->v[ENERGY_SIGN][i])) {
            fprintf(stderr, "unexpected proof state at row %zu, injected fault %d\n", i, fault);
            exit(EXIT_FAILURE);
        }
    }
}

static void check(const engine *e, const results *actual, const results *expected)
{
    for (size_t f = 0; f < OUTPUTS; ++f) {
        for (size_t i = 0; i < ROWS; ++i) {
            if (actual->v[f][i] != expected->v[f][i]) {
                fprintf(stderr, "%s field %zu row %zu got %" PRId64 " expected %" PRId64 "\n",
                        e->name, f, i, actual->v[f][i], expected->v[f][i]);
                exit(EXIT_FAILURE);
            }
        }
    }
}

static void compare(const batch *in, size_t count, const engine *list, size_t n, int fault)
{
    results expected, actual;
    oracle(in, &expected, count, fault);
    for (size_t j = 0; j < n; ++j) {
        memset(&actual, 0xa5, sizeof(actual));
        list[j].run(in, &actual, count);
        check(&list[j], &actual, &expected);
    }
}

static void verify(const engine *list, size_t n)
{
    batch in;
    for (size_t j = 0; j < BATCHES; ++j) {
        generate(&in, ROWS*j);
        compare(&in, ROWS, list, n, -1);
    }
    for (size_t count = 0; count < ROWS; ++count)
        compare(&in, count, list, n, -1);

    /* Every field in every position, including the last partial vector. */
    size_t mutations = 0;
    for (size_t f = 0; f < INPUTS; ++f) {
        for (size_t i = 0; i < ROWS; ++i) {
            const int64_t old = in.v[f][i];
            int lower = ((f == P || f == Q) && old == 8191)
                || (f == K && old == 15) || (f == NUM && old == 5*in.v[DEN][i] - 1);
            in.v[f][i] = old + (lower ? -1 : 1);
            compare(&in, ROWS, list, n, (int)i);
            compare(&in, i + 1, list, n, (int)i);
            in.v[f][i] = old;
            ++mutations;
        }
    }
    printf("native rows=%d outputs=%d prefixes=%d mutations=%zu engines=",
           ROWS * BATCHES, OUTPUTS, ROWS, mutations);
    for (size_t j = 0; j < n; ++j)
        printf("%s%s", j == 0 ? "" : ",", list[j].name);
    printf(" dispatch=%s differing_bits=0 PASS\n", list[n-1].name);
}

static int64_t nanoseconds(void)
{
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t) != 0) {
        perror("clock_gettime");
        exit(EXIT_FAILURE);
    }
    return (int64_t)t.tv_sec * INT64_C(1000000000) + t.tv_nsec;
}

static int order(const void *x, const void *y)
{
    const int64_t a = *(const int64_t *)x, b = *(const int64_t *)y;
    return (a > b) - (a < b);
}

static void benchmark(const engine *list, size_t n)
{
    batch in;
    results actual, expected;
    int64_t times[3][TRIALS];
    generate(&in, ROWS);
    oracle(&in, &expected, ROWS, -1);
    for (size_t r = 0; r < TRIALS; ++r) {
        for (size_t j = 0; j < n; ++j) {
            const size_t id = (j + r) % n;
            kernel volatile run = list[id].run;
            run(&in, &actual, ROWS);
            int64_t start = nanoseconds();
            for (size_t rep = 0; rep < REPEATS; ++rep)
                run(&in, &actual, ROWS);
            times[id][r] = nanoseconds() - start;
            check(&list[id], &actual, &expected);
        }
    }
    printf("bench rows_per_batch=%d repetitions=%d trials=%d\n", ROWS, REPEATS, TRIALS);
    for (size_t j = 0; j < n; ++j) {
        qsort(times[j], TRIALS, sizeof(times[j][0]), order);
        const int64_t median = times[j][TRIALS / 2];
        if (median <= 0) {
            fprintf(stderr, "timer resolution too low\n");
            exit(EXIT_FAILURE);
        }
        printf("%s median_ns_per_row=%.3f speedup=%.3fx\n", list[j].name,
               (double)median / (ROWS * REPEATS), (double)times[0][TRIALS / 2] / median);
    }
}

int main(int argc, char **argv)
{
    if (argc > 2 || (argc == 2 && strcmp(argv[1], "--bench") != 0)) {
        fprintf(stderr, "usage: %s [--bench]\n", argv[0]);
        return EXIT_FAILURE;
    }
    engine list[3];
    const size_t n = dispatch(list);
    verify(list, n);
    if (argc == 2)
        benchmark(list, n);
    return EXIT_SUCCESS;
}
