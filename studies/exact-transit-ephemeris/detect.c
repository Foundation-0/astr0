/* Offline paired transit and velocity tests. See detection.md for the design. */
#include <inttypes.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifndef NPERM
#define NPERM 10000
#endif
_Static_assert(NPERM > 0 && NPERM <= 10000, "invalid permutation count");
_Static_assert(INT_MAX >= 2147483647, "requires 32-bit or wider int");

enum {
    CELLS = 8, VISITS = 20, N = CELLS * VISITS,
    METHODS = 6, REPS = 32, FAMILY = 2 * REPS * METHODS
};

struct sample {
    int value, psi, rank;
};

struct channel {
    struct sample data[N];
    int levels[N], distinct;
};

struct test {
    int64_t first, second, checksum;
    int winner, hits, reject;
};

struct trial {
    struct channel transit, rv;
    struct test results[METHODS];
};

static int compare_ints(const void *pa, const void *pb)
{
    const int a = *(const int *)pa, b = *(const int *)pb;
    return (a > b) - (a < b);
}

/* The sample median, upper-trimmed scale and distinct levels are invariant
   under permutation. Center and scale are in doubled measurement units. */
static void prepare(struct channel *ch)
{
    int sorted[N], residual[N];
    for (int i = 0; i < N; ++i)
        sorted[i] = ch->data[i].value;
    qsort(sorted, N, sizeof *sorted, compare_ints);
    int center = sorted[N / 2 - 1] + sorted[N / 2];
    for (int i = 0; i < N; ++i)
        residual[i] = abs(2 * sorted[i] - center);
    qsort(residual, N, sizeof *residual, compare_ints);
    int clip = residual[3 * N / 4 - 1];
    if (clip < 20)
        clip = 20;
    ch->distinct = 0;
    for (int i = 0; i < N; ++i) {
        if (i == 0 || sorted[i] != sorted[i - 1])
            ch->levels[ch->distinct++] = sorted[i];
    }
    for (int i = 0; i < N; ++i) {
        struct sample *x = &ch->data[i];
        int z = 2 * x->value - center;
        x->psi = z < -clip ? -clip : z > clip ? clip : z;
        x->rank = 0;
        while (ch->levels[x->rank] != x->value)
            ++x->rank;
    }
}

static void fold(const struct channel *ch, const int perm[N], int u[3][CELLS])
{
    for (int j = 0; j < CELLS; ++j) {
        unsigned char hist[N];
        memset(hist, 0, (size_t)ch->distinct);
        int sum = 0, psi = 0;
        for (int q = 0; q < VISITS; ++q) {
            struct sample x = ch->data[perm[j * VISITS + q]];
            sum += x.value;
            psi += x.psi;
            ++hist[x.rank];
        }
        /* The histogram of 20 observations contains both central ranks. */
        int k = 0, count = hist[0];
        while (count < VISITS / 2)
            count += hist[++k];
        int left = ch->levels[k];
        while (count <= VISITS / 2)
            count += hist[++k];
        u[0][j] = sum;
        u[1][j] = left + ch->levels[k];
        u[2][j] = psi;
    }
}

/* Each bin has magnitude at most 20 * 100. Each contrast is below 50000,
   so even 10000 sums of 2 * 25 * 50000^2 fit in signed 64 bits. */
static int64_t square(int x)
{
    return (int64_t)x * x;
}

static void compare_periods(struct test *test, int observed, int64_t a, int64_t b)
{
    int64_t score = a > b ? a : b;
    if (observed) {
        test->first = a;
        test->second = b;
        test->winner = a == b ? 0 : a > b ? 1 : 2;
    } else {
        test->hits += score >= test->first && score >= test->second;
        test->checksum += score;
    }
}

static void scan(struct trial *trial, const int perm[N], int observed)
{
    int bins[3][CELLS];
    fold(&trial->transit, perm, bins);
    for (int m = 0; m < 3; ++m) {
        const int *u = bins[m];
        int sum = 0;
        for (int j = 0; j < CELLS; ++j)
            sum += u[j];
        int a = sum - 8 * u[0], b = sum - 4 * (u[0] + u[4]);
        compare_periods(&trial->results[m], observed,
                        a > 0 ? 3 * square(a) : 0, b > 0 ? 7 * square(b) : 0);
    }
    fold(&trial->rv, perm, bins);
    for (int m = 0; m < 3; ++m) {
        const int *u = bins[m];
        int c = 5 * (u[0] - u[4]) + 3 * (u[1] - u[5]) - 4 * (u[3] - u[7]);
        int s = 4 * (u[1] - u[5]) + 5 * (u[2] - u[6]) + 3 * (u[3] - u[7]);
        int c2 = u[0] - u[2] + u[4] - u[6];
        int s2 = u[1] - u[3] + u[5] - u[7];
        compare_periods(&trial->results[m + 3], observed,
                        square(c) + square(s), 25 * (square(c2) + square(s2)));
    }
}

static int draw(uint32_t *state, int n)
{
    const uint32_t bound = (uint32_t)n;
    const uint32_t limit = UINT32_MAX - UINT32_MAX % bound;
    uint32_t x;
    do {
        uint32_t z = *state;
        z ^= z << 13;
        z ^= z >> 17;
        z ^= z << 5;
        *state = z;
        x = z - 1;  /* Nonzero xorshift states map to [0, 2^32 - 2]. */
    } while (x >= limit);
    return (int)(x % bound);
}

static void shuffle(uint32_t *state, int perm[N])
{
    for (int i = 0; i < N; ++i)
        perm[i] = i;
    for (int i = N - 1; i > 0; --i) {
        int j = draw(state, i + 1);
        int tmp = perm[i];
        perm[i] = perm[j];
        perm[j] = tmp;
    }
}

enum { RATES = 3 };
static const int rates[RATES] = {0, 10, 25};
static const char *const names[METHODS] = {
    "BLS", "box_median", "box_Huber", "LS", "rv_median", "rv_Huber"
};
static struct trial trials[RATES][REPS][2];

static void generate(int r)
{
    static const int sine[CELLS] = {0, 4, 5, 3, 0, -4, -5, -3};
    static const int harmonic[CELLS] = {0, 1, 0, -1, 0, 1, 0, -1};
    uint32_t state = 987654321u + 100003u * (uint32_t)r;
    int flux[N], velocity[N], sign[N], pf[N], pv[N];
    for (int i = 0; i < N; ++i) {
        flux[i] = 2 * draw(&state, 2) - 1;
        velocity[i] = 2 * draw(&state, 2) - 1;
        sign[i] = 2 * draw(&state, 2) - 1;
    }
    shuffle(&state, pf);
    shuffle(&state, pv);
    for (int k = 0; k < RATES; ++k) {
        int outliers = rates[k] * N / 100;
        for (int signal = 0; signal <= 1; ++signal) {
            struct trial *t = &trials[k][r][signal];
            for (int i = 0; i < N; ++i) {
                int j = i / VISITS;
                int in_box = j == 0 || (r % 2 && j == 4);
                int rv = r % 2 ? -10 * harmonic[j] : -2 * sine[j];
                t->transit.data[i].value = pf[i] < outliers ? 100 :
                    flux[i] - 10 * signal * in_box;
                t->rv.data[i].value = pv[i] < outliers ? 100 * sign[i] :
                    velocity[i] + signal * rv;
            }
            prepare(&t->transit);
            prepare(&t->rv);
        }
    }
}

static int compare_hits(const void *pa, const void *pb)
{
    struct test *const *a = pa, *const *b = pb;
    return (*a)->hits - (*b)->hits;
}

static void holm(int k)
{
    struct test *order[FAMILY];
    int n = 0;
    for (int r = 0; r < REPS; ++r)
        for (int signal = 0; signal <= 1; ++signal)
            for (int m = 0; m < METHODS; ++m)
                order[n++] = &trials[k][r][signal].results[m];
    qsort(order, FAMILY, sizeof *order, compare_hits);
    for (int i = 0; i < FAMILY; ++i) {
        if (20 * (1 + order[i]->hits) * (FAMILY - i) > NPERM + 1)
            break;
        order[i]->reject = 1;
    }
}

static void report(void)
{
    for (int k = 0; k < RATES; ++k) {
        holm(k);
        for (int r = 0; r < REPS; ++r)
            for (int signal = 0; signal <= 1; ++signal)
                for (int m = 0; m < METHODS; ++m) {
                    const struct test *x = &trials[k][r][signal].results[m];
                    printf("series %d %d %d %s %" PRId64 " %" PRId64 " %d %" PRId64 " %d\n",
                           rates[k], r, signal, names[m], x->first, x->second,
                           x->hits, x->checksum, x->reject);
                }
    }
    for (int k = 0; k < RATES; ++k)
        for (int m = 0; m < METHODS; ++m) {
            int correct = 0, wrong = 0, fa = 0;
            for (int r = 0; r < REPS; ++r) {
                const struct test *x = &trials[k][r][1].results[m];
                if (x->reject) {
                    if (x->winner == 1 + r % 2)
                        ++correct;
                    else
                        ++wrong;
                }
                fa += trials[k][r][0].results[m].reject;
            }
            printf("summary %d %s %d %d %d\n", rates[k], names[m], correct, wrong, fa);
        }
}

int main(void)
{
    int perm[N];
    uint32_t state = 123456789u;
    struct timespec start, end;
    for (int r = 0; r < REPS; ++r)
        generate(r);
    for (int i = 0; i < N; ++i)
        perm[i] = i;
    if (timespec_get(&start, TIME_UTC) != TIME_UTC)
        return EXIT_FAILURE;
    for (int p = 0; p <= NPERM; ++p) {
        if (p)
            shuffle(&state, perm);
        for (int k = 0; k < RATES; ++k)
            for (int r = 0; r < REPS; ++r)
                for (int signal = 0; signal <= 1; ++signal)
                    scan(&trials[k][r][signal], perm, p == 0);
    }
    if (timespec_get(&end, TIME_UTC) != TIME_UTC)
        return EXIT_FAILURE;
    int64_t ns = ((int64_t)end.tv_sec - (int64_t)start.tv_sec) * INT64_C(1000000000)
                 + end.tv_nsec - start.tv_nsec;
    if (ns <= 0)
        return EXIT_FAILURE;
    int scans = (NPERM + 1) * RATES * REPS * 2;
    fprintf(stderr, "scans=%d ns=%" PRId64 " scans/s=%" PRId64 "\n",
            scans, ns, scans * INT64_C(1000000000) / ns);
    report();
    return ferror(stdout) ? EXIT_FAILURE : EXIT_SUCCESS;
}
