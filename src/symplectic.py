"""Exact splitting Jacobians and oscillator drift witnesses."""

from dataclasses import dataclass
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import factorial
from re import fullmatch


@dataclass(frozen=True)
class _Cubic:
    """a + b*u + c*u² with u³ = 2. Rational results reduce to Fraction."""

    a: Q
    b: Q
    c: Q

    def __add__(self, other):
        if isinstance(other, _Cubic):
            return _reduce(self.a + other.a, self.b + other.b, self.c + other.c)
        return _Cubic(self.a + other, self.b, self.c)

    def __neg__(self):
        return _Cubic(-self.a, -self.b, -self.c)

    def __mul__(self, other):
        if isinstance(other, _Cubic):
            a, b, c = self.a, self.b, self.c
            x, y, z = other.a, other.b, other.c
            return _reduce(a*x + 2*(b*z + c*y), a*y + b*x + 2*c*z, a*z + b*y + c*x)
        return _reduce(self.a * other, self.b * other, self.c * other)

    __radd__ = __add__
    __rmul__ = __mul__


def _reduce(a, b, c):
    return _Cubic(a, b, c) if b or c else a


def _verlet(weights):
    return tuple(stage for w in weights
                 for stage in (("K", w * Q(1, 2)), ("D", w), ("K", w * Q(1, 2))))


# (2 - u)^(-1) is the outer weight in the classical fourth-order triple jump.
_OUTER = _Cubic(Q(2, 3), Q(1, 3), Q(1, 6))
_QUARTET = (Q(1, 6),) * 4
_HALF = Q(1, 2)
_METHODS = {
    "position-verlet": (2, (("D", _HALF), ("K", Q(1)), ("D", _HALF))),
    "velocity-verlet": (2, _verlet((Q(1),))),
    "two-half-steps": (2, _verlet((_HALF, _HALF))),
    "force-gradient": (4, (("K", Q(1, 6)), ("D", _HALF), ("G", Q(2, 3)),
                           ("D", _HALF), ("K", Q(1, 6)))),
    "rational-4": (4, _verlet(_QUARTET + (Q(-1, 3),) + _QUARTET)),
    "forest-ruth-yoshida": (4, _verlet((_OUTER, 1 + (-2)*_OUTER, _OUTER))),
}


def _multiply_series(left, right, order):
    out = {}
    for a, x in left.items():
        for b, y in right.items():
            if len(a) + len(b) <= order:
                out[a + b] = out.get(a + b, 0) + x*y
    return out


def check_order(stages, order):
    """Compare every noncommutative word through the claimed order to exp(D+K)."""
    if type(order) is not int or order < 1:
        raise ValueError("expected a positive order")
    series = {"": Q(1)}
    for op, w in stages:
        if op not in ("K", "D", "G") or type(w) not in (int, Q, _Cubic):
            raise ValueError("expected a splitting operator and an exact weight")
        if op == "G":
            # K + [K,[D,K]]/48, with powers of time implicit in word lengths.
            gradient = w * Q(1, 48)
            generator = {"K": w, "KDK": 2*gradient, "KKD": -gradient, "DKK": -gradient}
        else:
            generator = {op: w}
        power = {"": Q(1)}
        exponential = power.copy()
        for n in range(1, order + 1):
            power = _multiply_series(power, generator, order)
            for word, coefficient in power.items():
                value = coefficient * Q(1, factorial(n))
                exponential[word] = exponential.get(word, 0) + value
        series = _multiply_series(series, exponential, order)
    for n in range(1, order + 1):
        for letters in product("DK", repeat=n):
            word = "".join(letters)
            if series.get(word, 0) != Q(1, factorial(n)):
                raise ValueError(f"order condition failed for {word}")


def _multiply(left, right):
    columns = tuple(zip(*right))
    return tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in columns)
                 for row in left)


def _congruence(matrix, form):
    return _multiply(tuple(zip(*matrix)), _multiply(form, matrix))


def _determinant(matrix):
    # Reuse minors without dividing by a possibly algebraic pivot.
    @cache
    def minor(columns):
        if not columns:
            return 1
        row = matrix[len(matrix) - len(columns)]
        return sum((-1)**i * row[j] * minor(columns[:i] + columns[i+1:])
                   for i, j in enumerate(columns))

    return minor(tuple(range(len(matrix))))


def _block(a, b, c, d):
    return tuple(x + y for x, y in zip(a + c, b + d))


def _diagonal(n, value):
    return tuple(tuple(value if i == j else 0 for j in range(n)) for i in range(n))


def check_symplectic(matrix):
    """Check both identities in (q_1, ..., q_n, p_1, ..., p_n) order."""
    n, odd = divmod(len(matrix), 2)
    if odd or not n or any(len(row) != 2*n for row in matrix):
        raise ValueError("expected an even square matrix")
    if any(type(x) not in (int, Q, _Cubic) for row in matrix for x in row):
        raise ValueError("expected exact matrix entries")
    zero = _diagonal(n, 0)
    omega = _block(zero, _diagonal(n, 1), _diagonal(n, -1), zero)
    if _congruence(matrix, omega) != omega:
        raise ValueError("canonical form changed")
    if _determinant(matrix) != 1:
        raise ValueError("volume changed")


def _tidal():
    # Derivative of -r/|r|³ at the reference point, held fixed during a step.
    r = (1, 2, 2)
    radius = 3
    return tuple(tuple(Q(3*x*y - (i == j)*radius**2, radius**5)
                       for j, y in enumerate(r)) for i, x in enumerate(r))


_STEPS = {"harmonic": _HALF, "polynomial": Q(1), "kepler": _HALF}


@cache
def jacobian(method, system):
    """Return an immutable tangent map, including the moving polynomial Hessian."""
    order, stages = _METHODS[method]
    check_order(stages, order)
    dt = _STEPS[system]
    slope = _tidal() if system == "kepler" else ((Q(-1),),)
    n = len(slope)
    identity, zero = _diagonal(n, 1), _diagonal(n, 0)
    result = _diagonal(2*n, 1)
    # Only the nonlinear example requires state propagation.
    q, p = Q(0), Q(6)
    for op, weight in stages:
        h = dt * weight
        if op == "D":
            if system == "polynomial":
                q += h*p
            shear = _block(identity, _diagonal(n, h), zero, identity)
        else:
            correction = dt**2 / 24 if op == "G" else Q(0)
            tangent = slope
            if system == "polynomial":
                force, derivative = -9*q*q, -18*q
                p += h * (force + correction*derivative*force)
                tangent = ((derivative + correction*(derivative*derivative + (-18)*force),),)
            elif correction:
                square = _multiply(slope, slope)
                tangent = tuple(tuple(x + correction*y for x, y in zip(u, v))
                                for u, v in zip(slope, square))
            kick = tuple(tuple(h*x for x in row) for row in tangent)
            shear = _block(identity, zero, kick, identity)
        result = _multiply(shear, result)
    check_symplectic(result)
    return result


def _encode(x, cubic):
    if not cubic:
        return str(x)
    return [str(x.a), str(x.b), str(x.c)] if isinstance(x, _Cubic) else [str(x), "0", "0"]


def _symplectic(method, system):
    matrix = jacobian(method, system)
    entries = [[_encode(x, method == "forest-ruth-yoshida") for x in row]
               for row in matrix]
    return dict(kind="symplectic", method=method, system=system,
                dt=str(_STEPS[system]), jacobian=entries, det="1", form="canonical")


_DRIFT = ((Q(1), _HALF, 8), (Q(2), Q(1, 4), 6),
          (Q(3, 2), Q(1, 3), 5), (Q(1), Q(1), 9))


def _energy(matrix, omega, steps):
    q, p = Q(1), Q(0)
    (a, b), (c, d) = matrix
    for _ in range(steps):
        q, p = a*q + b*p, c*q + d*p
    return q*q + (p/omega)**2


def drift(omega, dt, steps):
    """Oscillator proofs for all initial data, plus samples from (1,0)."""
    if type(omega) not in (int, Q) or type(dt) not in (int, Q) or type(steps) is not int:
        raise ValueError("expected rational parameters and an integer step count")
    omega, dt = Q(omega), Q(dt)
    z = (omega*dt)**2
    if omega <= 0 or dt <= 0 or z >= 4 or steps < 1:
        raise ValueError("require positive steps and 0 < omega*dt < 2")
    factor = 1 - z/4
    euler = ((1, dt), (-omega**2 * dt, 1))
    verlet = ((1 - z/2, dt), (-omega**2 * dt * factor, 1 - z/2))
    energy = ((omega**2, 0), (0, 1))
    shadow = ((omega**2 * factor, 0), (0, 1))
    growth = _determinant(euler)
    if growth != 1 + z or _congruence(euler, energy) != ((omega**2*growth, 0), (0, growth)):
        raise ValueError("Euler growth mismatch")
    check_symplectic(verlet)
    if _congruence(verlet, shadow) != shadow:
        raise ValueError("shadow energy changed")
    eratio = _energy(euler, omega, steps)
    vratio = _energy(verlet, omega, steps)
    if eratio != growth**steps or not factor <= vratio <= 1:
        raise ValueError("energy witness mismatch")
    return dict(kind="drift", omega=str(omega), dt=str(dt), steps=str(steps),
                euler_det=str(growth), euler_energy_ratio=str(eratio),
                verlet_det="1", shadow_factor=str(factor),
                verlet_energy_ratio=str(vratio), shadow_ratio="1")


def records():
    for method, system in product(_METHODS, _STEPS):
        yield _symplectic(method, system)
    for case in _DRIFT:
        yield drift(*case)


def verify(record):
    """Validate the named witness, including every serialized component."""
    if type(record) is not dict:
        raise ValueError("expected a certificate object")
    if record.get("kind") == "symplectic":
        method, system = record.get("method"), record.get("system")
        if (type(method) is not str or method not in _METHODS or
                type(system) is not str or system not in _STEPS):
            raise ValueError("unknown splitting or system")
        if record == _symplectic(method, system):
            return True
    if record.get("kind") == "drift":
        # Bound untrusted operands before parsing fractions or iterating a map.
        omega, dt, steps = (record.get(k) for k in ("omega", "dt", "steps"))
        if any(type(x) is not str or not fullmatch(r"[1-9][0-9]{0,18}(?:/[1-9][0-9]{0,18})?", x)
               for x in (omega, dt)):
            raise ValueError("invalid oscillator parameters")
        if type(steps) is not str or not fullmatch(r"[1-9][0-9]?", steps) or int(steps) > 64:
            raise ValueError("expected 1 to 64 steps")
        if record == drift(Q(omega), Q(dt), int(steps)):
            return True
    raise ValueError("invalid symplectic or drift certificate")
