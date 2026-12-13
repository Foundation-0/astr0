"""Two local minima for one synthetic transit and eccentric velocity data set."""

from fractions import Fraction as Q
from math import ceil, floor
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from enclose import I, Jet, inertia, interval, inverse_midpoint, krawczyk
from windows import BRIGHT, DATES, DOMAIN, GAP, HALF, P, period_bands

LIMIT = Q(5, 8)
TERMS = 96
COEFFICIENTS = [interval(Q((-1)**i, 2*i + 1)) for i in range(TERMS)]
# A common envelope for the alternating-series error and both derivative
# errors. A'(z) = (1 - (-z^2)^TERMS)/(1+z^2) for the finite sum A.
EPS = (2*TERMS + 2) * LIMIT**(2*TERMS - 1)
TAIL = interval(-EPS, EPS)


def atan_sum(x):
    r = COEFFICIENTS[-1]
    square = x * x
    for c in reversed(COEFFICIENTS[:-1]):
        r = c + square * r
    return x * r


# Machin's identity. The same interval covers the finite rational constant
# and pi, so both clock laws are tested in a single pass.
PI = 16 * (atan_sum(interval(Q(1, 5))) + TAIL) - 4 * (atan_sum(interval(Q(1, 239))) + TAIL)


def atan(x):
    if x.mag() > LIMIT:
        raise ArithmeticError("outside the Taylor chart")
    return I(atan_sum(I(x.lo, x.lo)).lo, atan_sum(I(x.hi, x.hi)).hi) + TAIL


def elements(u, v):
    # Stereographic coordinates of (e cos w, e sin w, sqrt(1-e^2)).
    d = 1 + u*u + v*v
    h, k, beta = 2*u/d, 2*v/d, 2/d - 1
    c0 = h * (1 + k/(1 + beta)) / (1 + k)
    s0 = 1 - h*h / ((1 + beta) * (1 + k))
    return h, k, beta, c0, s0


def rotate(c0, s0, z):
    # z = tan((F-F0)/2), F = E + w.
    square = z*z
    a, b = (1 - square)/(1 + square), 2*z/(1 + square)
    return c0*a - s0*b, s0*a + c0*b


def anomaly(h, k, c0, s0, mean):
    """Enclose the time root and differentiate it twice by H(z(x),x)=0."""
    a, b, c, s = h.x, k.x, c0.x, s0.x
    size = a.mag() + b.mag()
    slope = interval(2*(1-size)/(1+LIMIT**2), 2*(1+size)) + 2*TAIL

    def clock(z):
        co, si = rotate(c, s, z)
        return 2*atan(z) - a*(si-s) + b*(co-c) - mean.x

    def derivative(z):
        co, si = rotate(c, s, z)
        return 2*(1 - a*co - b*si)/(1 + z*z) + 2*TAIL

    left, right = interval(-LIMIT), interval(LIMIT)
    if slope.lo <= 0 or clock(left).hi >= 0 or clock(right).lo <= 0:
        raise ArithmeticError("Kepler root not bracketed")
    z = interval(-LIMIT, LIMIT)
    for _ in range(24):
        mid = interval(z.mid())
        d = derivative(z)
        new = mid - clock(mid)/I(max(slope.lo, d.lo), min(slope.hi, d.hi))
        cut = I(max(z.lo, new.lo), min(z.hi, new.hi))
        if cut.hi - cut.lo >= z.hi - z.lo - 2:
            break
        z = cut
    dz = derivative(z)
    inv = 1/(1 + z*z)
    angle = atan(z)

    def residual(t):
        co, si = rotate(c0, s0, t)
        arc = t.compose(angle, inv + TAIL, -2*z*inv*inv + TAIL)
        return 2*arc - h*(si-s0) + k*(co-c0) - mean

    # First hold z constant. Then set its first derivatives and leave
    # out z'' so the only missing contribution to H'' is H_z z''.
    g = [-x/dz for x in residual(Jet(z)).g]
    return Jet(z, g, [-x/dz for x in residual(Jet(z, g)).h])


def velocity(orbit, amplitude, phase):
    h, k, beta, c0, s0 = orbit
    z = anomaly(h, k, c0, s0, phase * (2*PI))
    co, si = rotate(c0, s0, z)
    projection = h*co + k*si
    return amplitude * beta * (co - h*projection/(1 + beta))/(1 - projection)


# Day offsets from three conjunctions. Each synthetic velocity is rounded
# to the nearest 1/10000 of the injected semi-amplitude.
VISITS = ((0, -19), (0, -13), (0, -6), (0, 0), (0, 5),
          (2, -9), (2, -3), (2, 7), (2, 12), (2, 18),
          (4, -16), (4, -4), (4, 2), (4, 11), (4, 19))


def generate():
    # A second derivation, using e*cos(E), e*sin(E) and scalar bisection.
    # u=1/24 and v=1/4 give h=48/613, k=288/613 and beta=539/613.
    h, k, beta = Q(48, 613), Q(288, 613), Q(539, 613)
    e2 = h*h + k*k
    c0, s0 = (k+e2)/(1+k), beta*h/(1+k)
    if e2 + beta*beta != 1 or c0*c0 + s0*s0 != e2:
        raise ArithmeticError("invalid injected eccentricity")
    orbit = elements(Jet(Q(1, 24)), Jet(Q(1, 4)))
    for _, day in VISITS:
        v = velocity(orbit, Jet(1), Jet(day/P)).x
        lo, hi = v.bounds()
        if round(10000*lo) != round(10000*hi):
            raise ArithmeticError("ambiguous synthetic velocity")
        z = interval(-LIMIT, LIMIT)
        for _ in range(36):
            mid = interval(z.mid())
            sine = ((1-mid*mid)*s0 + 2*mid*c0)/(1+mid*mid)
            residual = 2*atan(mid) - sine + s0 - 2*PI*(day/P)
            if residual.lo > 0:
                z = I(z.lo, mid.hi)
            elif residual.hi < 0:
                z = I(mid.lo, z.hi)
            else:
                break
        if day == 0:
            z = interval(0)
        co = ((1-z*z)*c0 - 2*z*s0)/(1+z*z)
        si = ((1-z*z)*s0 + 2*z*c0)/(1+z*z)
        alt = (h*(co-e2) - k*beta*si)/(e2*(1-co)) + h
        digit = round(10000*lo)
        if any(round(10000*x) != digit for x in alt.bounds()):
            raise ArithmeticError("independent Kepler calculation disagrees")
        yield Q(digit, 10000)


def transit(offset, depth, width):
    # Positive flux deficit. Check the entire box against all contact times.
    distance = offset if offset.x.lo >= 0 else -offset
    if distance.x.lo < 0:
        distance = Jet(I(0, max(-offset.x.lo, offset.x.hi)))
    if (distance - width/2).x.hi < 0:
        return depth
    if (distance - width).x.lo > 0:
        return Jet(0)
    if (distance - width/2).x.lo > 0 and (distance - width).x.hi < 0:
        return 2*depth*(1 - distance/width)
    raise ArithmeticError("a transit contact crosses the box")


def square(x):
    return x*x


def loss(centres, radius, cycles, data):
    if cycles not in (4, 8) or len(centres) != 7 or radius < 0:
        raise ValueError("invalid branch or box")
    u, v, amp, start, end, depth, duration = [
        Jet.variable(interval(x-radius, x+radius), i) for i, x in enumerate(centres)]
    # Timing coordinates are measured in ingress widths.
    epoch, drift = start/20, end/20
    period = (GAP + drift - epoch)/cycles
    orbit = elements(u, v)
    if min(amp.x.lo, depth.x.lo, duration.x.lo, orbit[2].x.lo, period.x.lo) <= 0:
        raise ArithmeticError("invalid physical domain")
    total = square(depth-1) + square(duration-1)
    for displacement in (epoch, drift):
        for tick, observed in ((-5, 0), (-3, Q(1, 2)), (0, 1), (3, Q(1, 2)), (5, 0)):
            t = Q(tick, 40) - displacement
            if 2*t.x.mag() >= period.x.bounds()[0]:
                raise ArithmeticError("ambiguous conjunction")
            total += square(transit(t, depth, duration/10) - observed)
    for (sector, day), y in zip(VISITS, data, strict=True):
        cycle = sector * cycles // 4
        phase = (sector*P + day - epoch)/period - cycle
        if phase.x.mag() >= Q(1, 2):
            raise ArithmeticError("ambiguous velocity cycle")
        total += square(velocity(orbit, amp, phase) - y)
    return total, period.x, orbit[0].x, orbit[1].x


def refine(n, data):
    # Newton iterations only propose centres. Nothing about convergence of
    # this rounded iteration is used in the proof below.
    x = [Q(1, 24), Q(1, 4 if n == 4 else 10), 1, 0, 0, 1, 1]
    scale = 10**19
    for _ in range(12):
        point = loss(x, Q(0), n, data)[0]
        pre = inverse_midpoint(point.hessian())
        delta = [sum(a*b.mid() for a, b in zip(row, point.g)) for row in pre]
        if max(map(abs, delta)) < Q(1, 10**18):
            return x, point
        x = [Q(round((t-d)*scale), scale) for t, d in zip(x, delta)]
    raise ArithmeticError("could not locate a centre")


def bracket(value, scale):
    a, b = value.bounds()
    return f"[{floor(a*scale)},{ceil(b*scale)}]/{scale}"


def certify(n, data, bands):
    radius = Q(1, 10**10)
    x, point = refine(n, data)
    box, period, h, k = loss(x, radius, n, data)
    norm, step, slack = krawczyk(point, box, radius)
    pivot = inertia(box.hessian())
    p, q = period.bounds()
    lo, hi = bands[0 if n == 8 else 1]
    if not (lo < p <= q < hi):
        raise ArithmeticError("period outside the timing band")
    if max(abs(x[3]), abs(x[4])) + radius >= Q(20, 10000):
        raise ArithmeticError("endpoint displacement beyond timing tolerance")
    # Verify the same four non-detections with the fitted epoch and width.
    for left, right in BRIGHT:
        for i in range(n+1):
            centre = interval(x[3]-radius, x[3]+radius)/20 + i*period
            a, b = centre.bounds()
            width = (x[6]+radius)/10
            if b+width > left and a-width < right:
                raise ArithmeticError("fitted transit in a bright sector")
    print(f"n={n} centre in units of 1e-19", *(int(t*10**19) for t in x))
    print(f"n={n} P={bracket(period, 10**10)} h={bracket(h, 10**7)} "
          f"k={bracket(k, 10**7)} loss={bracket(box.x, 10**12)}")
    print(f"n={n} norm<={ceil(norm*10**9)}/1e9 step<={ceil(step*10**20)}/1e20 "
          f"slack>={floor(slack*10**16)}/1e16 inertia=7,0,0 pivot>={floor(pivot*10000)}/10000")
    if not (slack > Q(99999, 10**15) and pivot > Q(3, 10)):
        raise ArithmeticError("weaker certificate")
    return box.x, k


def main():
    data = tuple(generate())
    print("synthetic RV in units of 1e-4", *(int(v*10000) for v in data))
    bands = period_bands(DOMAIN, DATES, BRIGHT, HALF)
    long, k4 = certify(4, data, bands)
    short, k8 = certify(8, data, bands)
    gap = (short-long).bounds()[0]
    if gap <= Q(734, 10**7) or k4.lo <= k8.hi:
        raise ArithmeticError("unresolved orbit aliases")
    print(f"loss(8)-loss(4)>={floor(gap*10**12)}/1e12")


if __name__ == "__main__":
    main()
