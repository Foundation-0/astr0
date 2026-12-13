#include "lattice.h"

#if (defined(__x86_64__) || defined(__i386__)) && (defined(__GNUC__) || defined(__clang__))
#include <immintrin.h>
#define SIMD_X86 1
#define AVX2 __attribute__((target("avx2")))
#define AVX512F __attribute__((target("avx512f")))
#else
#define SIMD_X86 0
#endif

/* The harmonic kick uses the same shear as the drift, with a reversed
 * direction and a factor 1/32. Each directed spring impulse is odd in
 * separation, so a pair contributes exactly zero net momentum. */
enum action { HALF, SPRINGS, DRIFT };
typedef int (*shear_fn)(enum action, int32_t *, const int32_t *, size_t, int);

static int outside(int32_t x)
{
    return x < -LATTICE_LIMIT || x > LATTICE_LIMIT;
}

/* Given entry magnitudes below 2^29, a difference has magnitude below
 * 2^30, and even two half-kick terms sum to less than 2^26 in magnitude.
 * Checking the destination after each shear thus precedes any overflow.
 * This argument applies lane by lane to the vector implementations too. */
static int scalar_range(enum action op, int32_t *restrict dst,
                        const int32_t *restrict src, size_t n, int sign,
                        size_t begin, size_t end)
{
    for (size_t i = begin; i < end; ++i) {
        int32_t x = src[i];
        int32_t delta;
        if (op == SPRINGS) {
            int32_t left = src[i == 0 ? n - 1 : i - 1];
            int32_t right = src[i + 1 == n ? 0 : i + 1];
            delta = (left - x) / 32 + (right - x) / 32;
        } else {
            delta = op == HALF ? x / 32 : x / 16;
        }
        int32_t y = dst[i] + sign * delta;
        if (outside(y))
            return LATTICE_RANGE;
        dst[i] = y;
    }
    return LATTICE_OK;
}

static int scalar(enum action op, int32_t *dst, const int32_t *src, size_t n, int sign)
{
    return scalar_range(op, dst, src, n, sign, 0, n);
}

#if SIMD_X86
/* Arithmetic right shifts round down. Add 2^bits-1 to negative lanes first
 * so that the result agrees with signed division, including residual ticks. */
static AVX2 inline __m256i trunc8(__m256i x, int bits)
{
    __m256i bias = _mm256_srli_epi32(_mm256_srai_epi32(x, 31), 32 - bits);
    return _mm256_srai_epi32(_mm256_add_epi32(x, bias), bits);
}

static AVX2 int avx2(enum action op, int32_t *restrict dst,
                     const int32_t *restrict src, size_t n, int sign)
{
    /* The first and last spring sites require wraparound. Keep all
     * neighbor loads inside the array, even for very short rings. */
    size_t edge = op == SPRINGS;
    if (edge && scalar_range(op, dst, src, n, sign, 0, 1))
        return LATTICE_RANGE;
    __m256i largest = _mm256_setzero_si256();
    size_t i = edge;
    for (; i + 8 <= n - edge; i += 8) {
        __m256i x = _mm256_loadu_si256((const __m256i_u *)(src + i));
        __m256i delta;
        if (op == SPRINGS) {
            __m256i l = _mm256_loadu_si256((const __m256i_u *)(src + i - 1));
            __m256i r = _mm256_loadu_si256((const __m256i_u *)(src + i + 1));
            delta = _mm256_add_epi32(trunc8(_mm256_sub_epi32(l, x), 5),
                                     trunc8(_mm256_sub_epi32(r, x), 5));
        } else {
            delta = op == HALF ? trunc8(x, 5) : trunc8(x, 4);
        }
        __m256i y = _mm256_loadu_si256((const __m256i_u *)(dst + i));
        y = sign > 0 ? _mm256_add_epi32(y, delta) : _mm256_sub_epi32(y, delta);
        _mm256_storeu_si256((__m256i_u *)(dst + i), y);
        largest = _mm256_max_epi32(largest, _mm256_abs_epi32(y));
    }
    __m256i bad = _mm256_cmpgt_epi32(largest, _mm256_set1_epi32(LATTICE_LIMIT));
    if (_mm256_movemask_epi8(bad))
        return LATTICE_RANGE;
    return scalar_range(op, dst, src, n, sign, i, n);
}

static AVX512F inline __m512i trunc16(__m512i x, int bits)
{
    __m512i bias = _mm512_srli_epi32(_mm512_srai_epi32(x, 31), 32 - bits);
    return _mm512_srai_epi32(_mm512_add_epi32(x, bias), bits);
}

static AVX512F int avx512f(enum action op, int32_t *restrict dst,
                          const int32_t *restrict src, size_t n, int sign)
{
    size_t edge = op == SPRINGS;
    if (edge && scalar_range(op, dst, src, n, sign, 0, 1))
        return LATTICE_RANGE;
    __m512i largest = _mm512_setzero_si512();
    size_t i = edge;
    for (; i + 16 <= n - edge; i += 16) {
        __m512i x = _mm512_loadu_si512(src + i);
        __m512i delta;
        if (op == SPRINGS) {
            __m512i l = _mm512_loadu_si512(src + i - 1);
            __m512i r = _mm512_loadu_si512(src + i + 1);
            delta = _mm512_add_epi32(trunc16(_mm512_sub_epi32(l, x), 5),
                                     trunc16(_mm512_sub_epi32(r, x), 5));
        } else {
            delta = op == HALF ? trunc16(x, 5) : trunc16(x, 4);
        }
        __m512i y = _mm512_loadu_si512(dst + i);
        y = sign > 0 ? _mm512_add_epi32(y, delta) : _mm512_sub_epi32(y, delta);
        _mm512_storeu_si512(dst + i, y);
        largest = _mm512_max_epi32(largest, _mm512_abs_epi32(y));
    }
    if (_mm512_cmpgt_epi32_mask(largest, _mm512_set1_epi32(LATTICE_LIMIT)))
        return LATTICE_RANGE;
    return scalar_range(op, dst, src, n, sign, i, n);
}
#endif

int lattice_supported(int isa)
{
    switch (isa) {
    case LATTICE_AUTO:
    case LATTICE_SCALAR:
        return 1;
#if SIMD_X86
    case LATTICE_AVX2:
        return __builtin_cpu_supports("avx2") != 0;
    case LATTICE_AVX512F:
        return __builtin_cpu_supports("avx512f") != 0;
#endif
    default:
        return 0;
    }
}

static shear_fn select_shear(int isa)
{
#if SIMD_X86
    if ((isa == LATTICE_AUTO || isa == LATTICE_AVX512F) && lattice_supported(LATTICE_AVX512F))
        return avx512f;
    if ((isa == LATTICE_AUTO || isa == LATTICE_AVX2) && lattice_supported(LATTICE_AVX2))
        return avx2;
#endif
    return (isa == LATTICE_AUTO || isa == LATTICE_SCALAR) ? scalar : NULL;
}

int lattice_run(int isa, int model, int32_t *q, int32_t *p,
                size_t n, size_t steps, int direction)
{
    if (isa < LATTICE_AUTO || isa > LATTICE_AVX512F ||
        (model != LATTICE_HARMONIC && model != LATTICE_PAIRS) ||
        (direction != -1 && direction != 1) || !q || !p || !n ||
        n > PTRDIFF_MAX / sizeof(*q))
        return LATTICE_INVALID;
    uintptr_t a = (uintptr_t)q, b = (uintptr_t)p;
    if ((a >= b ? a - b : b - a) < n * sizeof(*q))
        return LATTICE_INVALID;

    shear_fn shear = select_shear(isa);
    if (!shear)
        return LATTICE_UNAVAILABLE;
    for (size_t i = 0; i < n; ++i)
        if (outside(q[i]) || outside(p[i]))
            return LATTICE_RANGE;

    enum action kick = model == LATTICE_HARMONIC ? HALF : SPRINGS;
    int sign = model == LATTICE_HARMONIC ? -direction : direction;
    for (size_t step = 0; step < steps; ++step) {
        if (shear(kick, p, q, n, sign) ||
            shear(DRIFT, q, p, n, direction) ||
            shear(kick, p, q, n, sign))
            return LATTICE_RANGE;
    }
    return LATTICE_OK;
}

#ifdef SELFTEST
#include <stdio.h>
#include <string.h>

#define CHECK(condition) do { \
    if (!(condition)) { \
        fprintf(stderr, "lattice check failed at line %d\n", __LINE__); \
        return 1; \
    } \
} while (0)

static int64_t momentum(const int32_t *p, size_t n)
{
    int64_t result = 0;
    for (size_t i = 0; i < n; ++i)
        result += p[i];
    return result;
}

static int known_step(int isa, int model)
{
    /* A repeating three-site cell. On the ring its directed edge impulses
     * change from (2, 1, -3) to (2, 0, -3) between kicks. */
    const int32_t start_q[] = {-65, 1, 34}, start_p[] = {-13, 34, -12};
    const int32_t end_q[][3] = {{-65, 3, 34}, {-65, 3, 33}};
    const int32_t end_p[][3] = {{-9, 34, -14}, {-3, 31, -19}};
    int32_t q[33], p[33];
    for (size_t i = 0; i < 33; ++i) {
        q[i] = start_q[i % 3];
        p[i] = start_p[i % 3];
    }
    CHECK(lattice_run(isa, model, q, p, 33, 1, 1) == LATTICE_OK);
    for (size_t i = 0; i < 33; ++i) {
        CHECK(q[i] == end_q[model][i % 3]);
        CHECK(p[i] == end_p[model][i % 3]);
    }
    return 0;
}

static int trajectory(int isa, int model, size_t n, size_t steps)
{
    int32_t q[67], p[67], ref_q[67], ref_p[67];
    for (size_t i = 0; i < n; ++i) {
        q[i] = (int32_t)((i * 41989) % 123457) - 61728;
        p[i] = (int32_t)((i * 15277) % 23767) - 11883;
    }
    size_t bytes = n * sizeof(*q);
    memcpy(ref_q, q, bytes);
    memcpy(ref_p, p, bytes);
    int64_t total = momentum(p, n);
    for (size_t step = 0; step < steps; ++step) {
        CHECK(lattice_run(isa, model, q, p, n, 1, 1) == LATTICE_OK);
        if (model == LATTICE_PAIRS)
            CHECK(momentum(p, n) == total);
    }
    CHECK(lattice_run(LATTICE_SCALAR, model, ref_q, ref_p, n, steps, 1) == LATTICE_OK);
    CHECK(!memcmp(q, ref_q, bytes) && !memcmp(p, ref_p, bytes));
    CHECK(lattice_run(isa, model, q, p, n, steps, -1) == LATTICE_OK);
    for (size_t i = 0; i < n; ++i) {
        CHECK(q[i] == (int32_t)((i * 41989) % 123457) - 61728);
        CHECK(p[i] == (int32_t)((i * 15277) % 23767) - 11883);
    }
    return 0;
}

static int limits(int isa)
{
    /* Index 16 exercises vector range detection in both paths. */
    int32_t q[35] = {0}, p[35] = {0};
    q[16] = INT32_MIN;
    CHECK(lattice_run(isa, LATTICE_HARMONIC, q, p, 35, 0, 1) == LATTICE_RANGE);
    q[16] = -LATTICE_LIMIT;
    p[16] = LATTICE_LIMIT;
    CHECK(lattice_run(isa, LATTICE_HARMONIC, q, p, 35, 0, 1) == LATTICE_OK);
    CHECK(lattice_run(isa, LATTICE_HARMONIC, q, p, 35, 1, 1) == LATTICE_RANGE);
    q[16] = p[16] = LATTICE_LIMIT;
    CHECK(lattice_run(isa, LATTICE_HARMONIC, q, p, 35, 1, 1) == LATTICE_RANGE);
    q[16] = -LATTICE_LIMIT;
    p[16] = LATTICE_LIMIT - LATTICE_LIMIT / 32;
    CHECK(lattice_run(isa, LATTICE_HARMONIC, q, p, 35, 1, 1) == LATTICE_RANGE);
    q[16] = LATTICE_LIMIT;
    p[16] = q[15] = q[17] = -LATTICE_LIMIT;
    CHECK(lattice_run(isa, LATTICE_PAIRS, q, p, 35, 1, 1) == LATTICE_RANGE);
    return 0;
}

int main(void)
{
    int32_t q[3] = {0}, p[3] = {0};
    CHECK(!lattice_supported(-1) && !lattice_supported(4));
    CHECK(lattice_run(-1, 0, q, p, 3, 1, 1) == LATTICE_INVALID);
    CHECK(lattice_run(0, 2, q, p, 3, 1, 1) == LATTICE_INVALID);
    CHECK(lattice_run(0, 0, NULL, p, 3, 1, 1) == LATTICE_INVALID);
    CHECK(lattice_run(0, 0, q, q + 1, 2, 1, 1) == LATTICE_INVALID);
    CHECK(lattice_run(0, 0, q, p, 0, 1, 1) == LATTICE_INVALID);
    CHECK(lattice_run(0, 0, q, p, 3, 1, 0) == LATTICE_INVALID);
    for (int isa = LATTICE_AUTO; isa <= LATTICE_AVX512F; ++isa) {
        if (!lattice_supported(isa)) {
            CHECK(lattice_run(isa, 0, q, p, 3, 1, 1) == LATTICE_UNAVAILABLE);
            continue;
        }
        CHECK(limits(isa) == 0);
        for (int model = LATTICE_HARMONIC; model <= LATTICE_PAIRS; ++model) {
            CHECK(known_step(isa, model) == 0);
            for (size_t n = 1; n <= 35; ++n)
                CHECK(trajectory(isa, model, n, 19) == 0);
            CHECK(trajectory(isa, model, 67, 4096) == 0);
        }
    }
    puts("lattice self-test passed");
    return 0;
}
#endif
