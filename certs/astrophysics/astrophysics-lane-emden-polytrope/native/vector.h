/* Instantiated once at each width. Signed low dwords multiply into full qwords. */
#if LANES == 4
#define V __m256i
#define GET(f) _mm256_loadu_si256((const V *)&in->v[f][i])
#define PUT(f, x) _mm256_storeu_si256((V *)&out->v[f][i], x)
#define SET _mm256_set1_epi64x
#define ADD _mm256_add_epi64
#define SUB _mm256_sub_epi64
#define MUL _mm256_mul_epi32
#define GT _mm256_cmpgt_epi64
__attribute__((target("avx2")))
static void avx2(const batch *in, results *out, size_t count)
#elif LANES == 8
#define V __m512i
#define GET(f) _mm512_loadu_si512(&in->v[f][i])
#define PUT(f, x) _mm512_storeu_si512(&out->v[f][i], x)
#define SET _mm512_set1_epi64
#define ADD _mm512_add_epi64
#define SUB _mm512_sub_epi64
#define MUL _mm512_mul_epi32
#define GT(a,b) _mm512_maskz_mov_epi64(_mm512_cmpgt_epi64_mask(a,b), SET(-1))
__attribute__((target("avx512f")))
static void avx512f(const batch *in, results *out, size_t count)
#else
#error Unsupported lane count
#endif
{
    size_t i = 0;
    for (; i + LANES <= count; i += LANES) {
        const V p = GET(P), q = GET(Q), k = GET(K);
        const V x = MUL(p, p), y = MUL(q, q);
        const V y3 = ADD(ADD(y, y), y), h = ADD(x, y3);
        const V s0 = GET(S0), s5 = GET(S5);
        PUT(ZERO, ADD(ADD(s0, s0), ADD(GET(D0), y3)));
        PUT(FIVE, ADD(MUL(y, GET(D5)), ADD(MUL(ADD(h, h), s5), MUL(y3, y3))));

        const V m = ADD(ADD(k, k), SET(2));
        const V factor = MUL(m, ADD(m, SET(1)));
        PUT(SERIES, ADD(GET(AK), MUL(factor, GET(NEXT))));

        const V a = GET(NUM), b = GET(DEN), t = GET(UNIT);
        const V w = GET(OMEGA), u = GET(THERMAL), sum = ADD(u, w);
        const V b3 = ADD(ADD(b, b), b), gap = SUB(b3, a);
        PUT(BINDING, ADD(w, MUL(b3, t)));
        PUT(VIRIAL, ADD(MUL(b3, u), MUL(a, w)));
        PUT(ENERGY, ADD(sum, MUL(gap, t)));
        /* Each comparison produces -1 for true and 0 for false. */
        PUT(ENERGY_SIGN, SUB(GT(SET(0), sum), GT(sum, SET(0))));
        PUT(STABILITY, SUB(GT(SET(0), gap), GT(gap, SET(0))));
    }
    scalar_range(in, out, i, count);
}

#undef V
#undef GET
#undef PUT
#undef SET
#undef ADD
#undef SUB
#undef MUL
#undef GT
