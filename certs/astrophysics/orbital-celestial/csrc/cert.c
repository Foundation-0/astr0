/* Independent bounded rational arithmetic. A zero denominator propagates
 * failure. Keep magnitudes <= INT64_MAX, including negative numerators. */
#include "cert.h"

#include <stdint.h>
#include <string.h>

typedef int64_t integer;
typedef struct { integer n, d; } Q;
typedef struct { Q x[3]; } Vec;

static const Q invalid = {0, 0};
static const Q zero = {0, 1};
static const Q one = {1, 1};
static const Q two = {2, 1};

static integer magnitude(integer n) { return n < 0 ? -n : n; }

static integer gcd(integer a, integer b) {
    while (b) {
        integer r = a % b;
        a = b;
        b = r;
    }
    return a;
}

static Q reduce(integer n, integer d) {
    if (d <= 0) return invalid;
    integer g = gcd(magnitude(n), d);
    return (Q){n / g, d / g};
}

static integer decimal(const char **s) {
    const char *p = *s;
    integer x = 0;
    while (*p >= '0' && *p <= '9') {
        int v = *p++ - '0';
        if (x > (INT64_MAX - v) / 10) return -1;
        x = 10 * x + v;
    }
    if (*s == p || (**s == '0' && p - *s > 1)) return -1;
    *s = p;
    return x;
}

static Q parse(const char *s) {
    int negative = *s == '-';
    s += negative;
    integer n = decimal(&s), d = 1;
    if (n < 0 || (!n && negative)) return invalid;
    if (*s == '/') {
        ++s;
        d = decimal(&s);
        if (d < 2) return invalid;
    }
    if (*s || gcd(n, d) != 1) return invalid;
    return (Q){negative ? -n : n, d};
}

static int fits(integer a, integer b) {
    return !b || magnitude(a) <= INT64_MAX / magnitude(b);
}

static Q neg(Q a) { return (Q){-a.n, a.d}; }

static Q mul(Q a, Q b) {
    if (!a.d || !b.d) return invalid;
    integer g = gcd(magnitude(a.n), b.d), h = gcd(magnitude(b.n), a.d);
    a.n /= g;
    b.d /= g;
    b.n /= h;
    a.d /= h;
    if (!fits(a.n, b.n) || !fits(a.d, b.d)) return invalid;
    return (Q){a.n * b.n, a.d * b.d};
}

static Q divide(Q a, Q b) {
    if (!b.d || !b.n) return invalid;
    Q reciprocal = {b.n < 0 ? -b.d : b.d, magnitude(b.n)};
    return mul(a, reciprocal);
}

static Q add(Q a, Q b) {
    if (!a.d || !b.d) return invalid;
    integer g = gcd(a.d, b.d), l = b.d / g, r = a.d / g;
    if (!fits(a.n, l) || !fits(b.n, r) || !fits(a.d, l)) return invalid;
    integer u = a.n * l, v = b.n * r;
    if ((v > 0 && u > INT64_MAX - v) || (v < 0 && u < -INT64_MAX - v))
        return invalid;
    return reduce(u + v, a.d * l);
}

static Q sub(Q a, Q b) { return add(a, neg(b)); }
static Q sq(Q a) { return mul(a, a); }
static Q cube(Q a) { return mul(a, sq(a)); }
static Q number(integer n) { return (Q){n, 1}; }
static int same(Q a, Q b) { return a.d && a.n == b.n && a.d == b.d; }

static Vec vector(const char *const s[]) {
    return (Vec){{parse(s[0]), parse(s[1]), parse(s[2])}};
}

static Q dot(Vec a, Vec b) {
    Q total = zero;
    for (int i = 0; i < 3; ++i) total = add(total, mul(a.x[i], b.x[i]));
    return total;
}

/* mu, r[3], v[3], R, h[3], E, a or "-", A[3], e^2, family */
static int conic(const char *const f[]) {
    Q mu = parse(f[0]), radius = parse(f[7]), energy = parse(f[11]), e2 = parse(f[16]);
    Vec r = vector(f+1), v = vector(f+4), h = vector(f+8), a = vector(f+13);
    Q h2 = dot(h, h), a2 = dot(a, a), v2 = dot(v, v), rv = dot(r, v);
    if (mu.n <= 0 || radius.n <= 0 || h2.n <= 0 || !same(sq(radius), dot(r, r)))
        return 0;
    Q potential = divide(mu, radius);
    if (!same(v2, mul(two, add(energy, potential)))) return 0;
    for (int i = 0; i < 3; ++i) {
        int j = (i + 1) % 3, k = (i + 2) % 3;
        Q component = sub(mul(r.x[j], v.x[k]), mul(r.x[k], v.x[j]));
        /* Vector triple product, independent of the stored h. */
        Q lrl = sub(mul(sub(v2, potential), r.x[i]), mul(rv, v.x[i]));
        if (!same(component, h.x[i]) || !same(lrl, a.x[i])) return 0;
    }
    if (!same(dot(h, a), zero) || !same(a2, mul(e2, sq(mu))) ||
        !same(a2, add(sq(mu), mul(two, mul(energy, h2))))) return 0;
    if (energy.n < 0)
        return !strcmp(f[17], "elliptic") && e2.n < e2.d &&
            same(mul(parse(f[12]), mul(two, energy)), neg(mu));
    return !strcmp(f[12], "-") && (energy.n == 0 ?
        (!strcmp(f[17], "parabolic") && same(e2, one)) :
        (!strcmp(f[17], "hyperbolic") && e2.n > e2.d));
}

/* mu, point, x, y/sqrt(3), C, Uxx, Uxy/sqrt(3), Uyy, c2, c0, D, stability */
static int triangular(const char *const f[]) {
    Q mu = parse(f[0]), x = parse(f[2]), y = parse(f[3]), jacobi = parse(f[4]);
    Q xx = parse(f[5]), xy = parse(f[6]), yy = parse(f[7]);
    Q c2 = parse(f[8]), c0 = parse(f[9]), disc = parse(f[10]);
    Q three = number(3), four = number(4), primary = sub(one, mu);
    Q left = add(x, mu), right = sub(x, primary), y2 = mul(three, sq(y));
    if (mu.n <= 0 || mu.n > mu.d / 2 || !y.n ||
        strcmp(f[1], y.n > 0 ? "L4" : "L5")) return 0;
    if (!same(add(sq(left), y2), one) || !same(add(sq(right), y2), one)) return 0;
    Q center = add(mul(primary, left), mul(mu, right));
    if (!same(center, x) || !same(mul(add(primary, mu), y), y) ||
        !same(jacobi, add(two, add(sq(x), y2)))) return 0;
    Q moment = add(mul(primary, sq(left)), mul(mu, sq(right)));
    if (!same(xx, mul(three, moment)) || !same(xy, mul(three, mul(center, y))) ||
        !same(yy, mul(three, y2))) return 0;
    if (!same(c2, sub(four, add(xx, yy))) || !same(c0, sub(mul(xx, yy), mul(three, sq(xy)))) ||
        !same(disc, sub(sq(c2), mul(four, c0))) ||
        !same(disc, sub(one, mul(number(27), mul(primary, mu))))) return 0;
    return disc.n != 0 && !strcmp(f[11], disc.n > 0 ? "stable" : "unstable");
}

static int periods(const char *const f[]) {
    Q mu = parse(f[0]), a = parse(f[1]), b = parse(f[2]);
    Q t = parse(f[3]), u = parse(f[4]);
    return mu.n > 0 && a.n > 0 && b.n > 0 && !same(a, b) &&
        same(mul(mu, t), cube(a)) && same(mul(mu, u), cube(b)) &&
        same(mul(t, cube(b)), mul(u, cube(a)));
}

static integer root(integer n) {
    integer lo = 0, hi = 3037000500LL;
    while (hi - lo > 1) {
        integer mid = (hi + lo) / 2;
        if (mid > n / mid) hi = mid;
        else lo = mid;
    }
    return lo;
}

static int bracket(Q x, Q *lo, Q *hi) {
    if (x.n <= 0) return 0;
    integer r = root(x.n), s = root(x.d);
    if (r*r == x.n && s*s == x.d) {
        *lo = *hi = reduce(r, s);
    } else {
        const integer scale = 1048576;
        if (!fits(x.n, scale * scale)) return 0;
        integer k = root(x.n * scale * scale / x.d);
        *lo = reduce(k, scale);
        *hi = reduce(k + 1, scale);
    }
    return 1;
}

/* mu, r1, r2, a, c1^2, t1^2, c2^2, t2^2, lower, upper */
static int transfer(const char *const f[]) {
    Q mu = parse(f[0]), r = parse(f[1]), s = parse(f[2]), a = parse(f[3]);
    if (mu.n <= 0 || r.n <= 0 || s.n <= 0 || same(r, s) ||
        !same(mul(two, a), add(r, s))) return 0;
    Q lo = zero, hi = zero;
    for (int j = 0; j < 2; ++j) {
        Q c = parse(f[4+2*j]), t = parse(f[5+2*j]), radius = j ? s : r;
        if (!same(mul(radius, c), mu) || !same(mul(a, sub(mul(two, c), t)), mu))
            return 0;
        Q cl, ch, tl, th;
        if (!bracket(c, &cl, &ch) || !bracket(t, &tl, &th)) return 0;
        Q diff = sub(t, c);
        if (!diff.n) return 0;
        Q lower = diff.n > 0 ? sub(tl, ch) : sub(cl, th);
        if (!lower.d) return 0;
        lo = add(lo, lower.n < 0 ? zero : lower);
        hi = add(hi, diff.n > 0 ? sub(th, cl) : sub(ch, tl));
    }
    return same(sq(lo), parse(f[8])) && same(sq(hi), parse(f[9]));
}

/* omega, dt, n, Euler determinant and energy ratio, Verlet determinant,
 * shadow coefficient, physical energy ratio and shadow energy ratio */
static int drift(const char *const f[]) {
    Q w = parse(f[0]), dt = parse(f[1]), n = parse(f[2]), w2 = sq(w);
    Q z = sq(mul(w, dt)), factor = add(one, z);
    Q k = sub(one, divide(z, number(4))), diagonal = sub(one, divide(z, two));
    Q lower = neg(mul(dt, mul(w2, k)));
    if (w.n <= 0 || dt.n <= 0 || k.n <= 0 || n.d != 1 || n.n < 1 || n.n > 64 ||
        !same(factor, parse(f[3])) || !same(k, parse(f[6])) ||
        !same(sub(sq(diagonal), mul(dt, lower)), parse(f[5]))) return 0;
    Q x = one, p = zero, energy = one;
    for (int i = 0; i < n.n; ++i) {
        Q next = add(mul(x, diagonal), mul(dt, p));
        p = add(mul(lower, x), mul(diagonal, p));
        x = next;
        energy = mul(factor, energy);
    }
    Q ratio = divide(sq(p), w2);
    return same(energy, parse(f[4])) && same(add(sq(x), ratio), parse(f[7])) &&
        same(add(sq(x), divide(ratio, k)), parse(f[8])) && same(parse(f[8]), one);
}

int check_certificate(const char *kind, size_t length, const char *const f[]) {
    if (!kind || !f || length > 18) return 0;
    for (size_t j = 0; j < length; ++j) if (!f[j]) return 0;
    if (length == 18 && !strcmp(kind, "conic")) return conic(f);
    if (length == 12 && !strcmp(kind, "cr3bp")) return triangular(f);
    if (length == 5 && !strcmp(kind, "third_law")) return periods(f);
    if (length == 10 && !strcmp(kind, "hohmann")) return transfer(f);
    if (length == 9 && !strcmp(kind, "drift")) return drift(f);
    return 0;
}
