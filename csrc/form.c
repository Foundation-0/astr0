/* Exact congruence by a deterministic integer zero test. Handles very large
 * rational components without a multiple-precision runtime. */
#include "cert.h"

#include <stdint.h>

typedef uint64_t residue;
typedef struct { residue c[3]; } Element;

static int digit(char c) { return c >= '0' && c <= '9'; }

static int measure(const char *s, int *max_num, int *den_digits) {
    if (!s) return 0;
    const char *p = s + (*s == '-');
    if (!digit(*p) || (*p == '0' && (*s == '-' || p[1]))) return 0;
    int n = 0;
    while (digit(*p)) {
        if (++n > 1024) return 0;
        ++p;
    }
    if (n > *max_num) *max_num = n;
    if (!*p) return 1;
    if (*p++ != '/' || !digit(*p) || *p == '0') return 0;
    int d = 0;
    while (digit(*p)) {
        if (++d > 1024) return 0;
        ++p;
    }
    *den_digits += d;
    return !*p;
}

static int prime(residue p) {
    /* Called only for odd candidates above 10^9. */
    for (residue i = 3; i*i <= p; i += 2)
        if (p % i == 0) return 0;
    return 1;
}

static residue read_mod(const char **s, residue p) {
    residue x = 0;
    while (digit(**s)) {
        x = (10*x + (unsigned)(**s - '0')) % p;
        ++*s;
    }
    return x;
}

static int convert(const char *s, residue p, residue *value) {
    int negative = *s == '-';
    s += negative;
    residue x = read_mod(&s, p);
    if (negative && x) x = p - x;
    if (*s == '/') {
        ++s;
        residue y = read_mod(&s, p);
        if (!y) return 0;  /* Discard primes dividing a denominator. */
        for (residue k = p-2; k; k >>= 1) {
            if (k & 1) x = (x*y) % p;
            y = (y*y) % p;
        }
    }
    *value = x;
    return 1;
}

/* Compute the column pairings directly. With p < 1.1*10^9 even
 * 2*(p-1)^2 fits in 64 bits. Reduce powers using u^3 = 2. */
static int preserves(int n, int degree, Element m[6][6], residue p) {
    int half = n / 2;
    for (int i = 0; i < n; ++i) {
        for (int j = i+1; j < n; ++j) {
            Element sum = {{0}};
            for (int k = 0; k < n; ++k) {
                int l = (k + half) % n;
                for (int a = 0; a < degree; ++a) {
                    for (int b = 0; b < degree; ++b) {
                        int power = a+b;
                        residue t = m[k][i].c[a] * m[l][j].c[b];
                        if (power >= 3) {
                            t *= 2;
                            power -= 3;
                        }
                        t %= p;
                        sum.c[power] = (sum.c[power] + (k < half ? t : p-t)) % p;
                    }
                }
            }
            if (sum.c[0] != (residue)(j == i+half) || sum.c[1] || sum.c[2]) return 0;
        }
    }
    return 1;
}

int check_form(int n, int degree, size_t length, const char *const entries[]) {
    if (!entries || (n != 2 && n != 6) || (degree != 1 && degree != 3) ||
        length != (size_t)(n*n*degree)) return 0;
    int max_num = 0, den_digits = 0;
    for (size_t i = 0; i < length; ++i)
        if (!measure(entries[i], &max_num, &den_digits)) return 0;

    /* Clear each residual with D, the product of all component denominators.
     * Every term uses two distinct matrix entries. There are at most 6*3
     * terms per coefficient, each weighted by at most 2. Hence the cleared
     * integer has magnitude < 10^(2*max_num + den_digits + 2). Once the
     * product of distinct good primes exceeds this bound, zero is forced. */
    int remaining = 2*max_num + den_digits + 2;
    for (residue p = 1000000001; p < 1100000000; p += 2) {
        if (!prime(p)) continue;
        Element m[6][6] = {0};
        size_t i = 0;
        for (; i < length; ++i) {
            size_t cell = i / degree;
            if (!convert(entries[i], p, &m[cell/n][cell%n].c[i%degree])) break;
        }
        if (i != length) continue;
        if (!preserves(n, degree, m, p)) return 0;
        remaining -= 9;
        if (remaining <= 0) return 1;
    }
    return 0;
}
