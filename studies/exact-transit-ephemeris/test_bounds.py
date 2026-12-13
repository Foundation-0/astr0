"""Independent exact-answer checks of the orbit and the follow-up cadence."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import detect
from windows import BRIGHT, DATES, DOMAIN, GAP, HALF, P, period_bands
from enclose import AXES, Jet, inertia, interval, krawczyk
from orbit import elements, transit, velocity


def contains(x, value):
    a, b = x.bounds()
    if not a <= value <= b:
        raise ArithmeticError((a, value, b))


def fails(exception, function, *args):
    try:
        function(*args)
    except exception:
        return
    raise RuntimeError(f"expected {exception} from {function}")


def follow_up():
    # Represent a visit by cycle and exact (cos, sin) of its within-cycle
    # phase in fifths. Generate the four quadrants by a quarter-turn.
    visits = []
    for quadrant in range(4):
        for x, y in ((5, 0), (3, 4)):
            for _ in range(quadrant):
                x, y = -y, x
            visits.extend((k, x, y) for k in (0, 1, 3, 4) for _ in range(5))
    rows = [detect.series(*key) for key in detect.SERIES]
    flux, rv = map(detect.Folds, zip(*rows))
    measured = list(detect.scores(flux, rv, list(range(len(visits)))))
    bands = period_bands(DOMAIN, DATES, BRIGHT, HALF)
    if len(bands) != 2 or visits[-1][0]*P != GAP:
        raise ArithmeticError("follow-up has different baseline or candidate count")
    for trial, (lo, hi) in enumerate(reversed(bands)):
        harmonic = 2*P/(lo+hi)
        if harmonic != 1 + trial:
            raise ArithmeticError("unexpected alias centre")
        # The nearest noncentral phase is over half a radian away.
        phases = [(x, y) if harmonic == 1 else (x*x-y*y, 2*x*y)
                  for _, x, y in visits]
        c, s = zip(*phases)
        on = [i for i, (x, y) in enumerate(phases) if y == 0 and x > 0]
        if sum(c) or sum(s) or HALF*16 >= lo:
            raise ArithmeticError("invalid follow-up design")
        # Fit the two levels and solve the full sinusoid normal equations.
        # In particular, the doubled-angle columns here are not orthogonal.
        cc, ss = sum(x*x for x in c), sum(y*y for y in s)
        cs = sum(x*y for x, y in phases)
        for i, (light, speed) in enumerate(rows):
            n, m = len(on), len(light)-len(on)
            inside = sum(light[j] for j in on)
            diff = Q(sum(light)-inside, m) - Q(inside, n)
            box = Q(n*m, n+m)*max(0, diff)**2
            vc = sum(x*z for x, z in zip(c, speed))
            vs = sum(y*z for y, z in zip(s, speed))
            wave = Q(ss*vc*vc - 2*cs*vc*vs + cc*vs*vs, cc*ss-cs*cs)
            if measured[0][i][trial] != 3360*box or measured[3][i][trial] != 2000*wave:
                raise ArithmeticError("least squares cross-check failed")


def main():
    follow_up()
    edges = [Q(-7, 3), Q(-1, 9), Q(0), Q(2, 13), Q(5, 2)]
    pairs = [(a, b) for a in edges for b in edges if a <= b]
    for first, second in product(pairs, repeat=2):
        x, y = interval(*first), interval(*second)
        for a, b in product(first, second):
            contains(x*y, a*b)
            contains(x-y, a-b)
            if second[0] <= 0 <= second[1]:
                fails(ZeroDivisionError, y.inverse)
            else:
                contains(x/y, a/b)

    # A non-polynomial test of all entries, with signed, non-dyadic data.
    p = [Q(i+1, 11) for i in AXES]
    xs = [Jet.variable(x, i) for i, x in enumerate(p)]
    w = [(-1)**j * (j+1) for j in AXES]
    t = sum(q*x for q, x in zip(w, p))
    u = sum(q*x for q, x in zip(w, xs))
    f = u*u/(1+u)
    contains(f.x, t*t/(1+t))
    for i in AXES:
        contains(f.g[i], w[i]*(1 - 1/(1+t)**2))
        for j in AXES:
            contains(f.hessian()[i][j], 2*w[i]*w[j]/(1+t)**3)

    # H_z is nonzero at conjunction. For a circular edge-on orbit the
    # zero-phase velocity vanishes, while dV/d(phase) = -2*pi*K.
    phase = Jet.variable(0, 0)
    rv = velocity(elements(Jet(0), Jet(0)), Jet(2), phase)
    contains(rv.x, Q(0))
    contains(rv.hessian()[0][0], Q(0))
    a, b = rv.g[0].bounds()
    if not -Q(12567, 1000) < a <= b < -Q(12566, 1000):
        raise ArithmeticError("circular velocity derivative")
    fails(ArithmeticError, transit, Jet(Q(1, 10)), Jet(1), Jet(Q(1, 10)))
    convex = sum(x*x for x in xs)
    contains(convex.x, sum(z*z for z in p))
    if inertia(convex.hessian()) != 2:
        raise ArithmeticError("quadratic inertia")
    fails(ArithmeticError, inertia, (-convex).hessian())
    fails(ArithmeticError, krawczyk, convex, convex, Q(1, 100))


if __name__ == "__main__":
    main()
