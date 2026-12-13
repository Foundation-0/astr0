"""Outward-rounded rational intervals and second derivatives in seven variables."""

from fractions import Fraction as Q

# All stored endpoints are integer multiples of 2^-128. Floor the lower
# endpoint and negate a floor for the upper, including for negative numbers.
S = 1 << 128


def interval(a, b=None):
    if b is None:
        b = a
    if not isinstance(a, (int, Q)) or not isinstance(b, (int, Q)):
        raise TypeError("expected rational endpoints")
    return I((a * S) // 1, -((-b * S) // 1))


class I:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        if lo > hi:
            raise ValueError("empty interval")
        self.lo, self.hi = lo, hi

    def bounds(self):
        return Q(self.lo, S), Q(self.hi, S)

    def mid(self):
        return Q(self.lo + self.hi, 2 * S)

    def mag(self):
        return Q(max(-self.lo, self.hi), S)

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, other):
        if isinstance(other, Jet):
            return NotImplemented
        if not isinstance(other, I):
            other = interval(other)
        return I(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, Jet):
            return NotImplemented
        if not isinstance(other, I):
            other = interval(other)
        if other is ZERO or self is ZERO:
            return ZERO
        p = (self.lo * other.lo, self.lo * other.hi,
             self.hi * other.lo, self.hi * other.hi)
        return I(min(p) // S, -(-max(p) // S))

    __rmul__ = __mul__

    def inverse(self):
        if self.lo <= 0 <= self.hi:
            raise ZeroDivisionError("interval contains zero")
        return I(S * S // self.hi, -((-S * S) // self.lo))

    def __truediv__(self, other):
        if isinstance(other, Jet):
            return NotImplemented
        if not isinstance(other, I):
            other = interval(other)
        return self * other.inverse()

    def __rtruediv__(self, other):
        return self.inverse() * other


ZERO, ONE = interval(0), interval(1)
AXES = range(7)
TRI = [(i, j) for i in AXES for j in range(i + 1)]
FLAT = [ZERO] * len(TRI)


class Jet:
    """Value, gradient and lower triangle of the symmetric Hessian."""

    def __init__(self, x, g=None, h=FLAT):
        self.x = x if isinstance(x, I) else interval(x)
        self.g = [ZERO] * len(AXES) if g is None else g
        self.h = h

    @classmethod
    def variable(cls, x, i):
        return cls(x, [ONE if j == i else ZERO for j in AXES])

    def __neg__(self):
        return Jet(-self.x, [-z for z in self.g], [-z for z in self.h])

    def __add__(self, b):
        if not isinstance(b, Jet):
            return Jet(self.x + b, self.g, self.h)
        return Jet(self.x + b.x, [u + v for u, v in zip(self.g, b.g)],
                   [u + v for u, v in zip(self.h, b.h)])

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        if not isinstance(b, Jet):
            return Jet(self.x * b, [z * b for z in self.g], [z * b for z in self.h])
        return Jet(self.x * b.x, [u * b.x + self.x * v for u, v in zip(self.g, b.g)],
                   [u * b.x + self.x * v + self.g[i] * b.g[j] + self.g[j] * b.g[i]
                    for u, v, (i, j) in zip(self.h, b.h, TRI)])

    __rmul__ = __mul__

    def compose(self, value, first, second):
        return Jet(value, [first * z for z in self.g],
                   [first * z + second * self.g[i] * self.g[j]
                    for z, (i, j) in zip(self.h, TRI)])

    def inverse(self):
        y = self.x.inverse()
        return self.compose(y, -y * y, 2 * y * y * y)

    def __truediv__(self, b):
        return self * (b.inverse() if isinstance(b, (Jet, I)) else Q(1, b))

    def __rtruediv__(self, b):
        return self.inverse() * b

    def hessian(self):
        matrix = [[ZERO for j in AXES] for i in AXES]
        for z, (i, j) in zip(self.h, TRI):
            matrix[i][j] = matrix[j][i] = z
        return matrix


def inverse_midpoint(matrix):
    """Gauss-Jordan over Q. The enclosure is only applied *after* inversion."""
    rows = [[v.mid() for v in row] + [Q(i == j) for j in AXES]
            for i, row in enumerate(matrix)]
    for i in AXES:
        rows[i] = [x / rows[i][i] for x in rows[i]]
        for j in AXES:
            if i != j:
                rows[j] = [x - rows[j][i] * y for x, y in zip(rows[j], rows[i])]
    return [row[len(AXES):] for row in rows]


def inertia(matrix):
    """Enclose all LDL^T pivots by symmetric elimination."""
    a = [row[:] for row in matrix]
    pivots = []
    for k in AXES:
        pivot = a[k][k]
        if pivot.lo <= 0:
            raise ArithmeticError("positive inertia not proved")
        pivots.append(pivot)
        for i in range(k + 1, len(a)):
            for j in range(k + 1, i + 1):
                a[i][j] = a[i][j] - a[i][k] * a[j][k] / pivot
    return min(v.bounds()[0] for v in pivots)


def krawczyk(point, box, radius):
    """Uniform infinity norm for equal radii, including centre evaluation error."""
    pre = inverse_midpoint(point.hessian())
    h = box.hessian()
    norm, step = Q(0), Q(0)
    for i, row in enumerate(pre):
        step = max(step, sum(a * b for a, b in zip(row, point.g)).mag())
        norm = max(norm, sum(((i == j) - sum(row[k] * h[k][j] for k in AXES)).mag()
                             for j in AXES))
    slack = radius * (1 - norm) - step
    if slack <= 0:
        raise ArithmeticError("Krawczyk inclusion failed")
    return norm, step, slack
