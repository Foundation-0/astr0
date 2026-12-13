"""Exact two-body and rotating-frame certificates.

All serialized numbers are reduced rational strings. A y coordinate or mixed
derivative tagged _sqrt3 is the rational coefficient of sqrt(3). Period
squares omit the common factor 4*pi**2.
"""

from fractions import Fraction as Q
from math import isqrt
from re import fullmatch


def _require(condition, reason):
    if not condition:
        raise ValueError(reason)


def _exact(x):
    _require(type(x) in (int, Q), "expected int or Fraction")
    return Q(x)


def _state_vector(values):
    _require(type(values) in (tuple, list) and len(values) == 3, "expected three coordinates")
    return tuple(map(_exact, values))


def _pair(mu, first, second):
    mu, first, second = map(_exact, (mu, first, second))
    _require(min(mu, first, second) > 0 and first != second, "invalid orbital parameters")
    return mu, first, second


def _certificate(**fields):
    verify(fields)
    return fields


def _number(text):
    # Reject exponent syntax before Fraction could allocate a huge integer.
    _require(type(text) is str and len(text) <= 256
             and fullmatch(r"-?[0-9]+(?:/[1-9][0-9]*)?", text), "invalid rational")
    value = Q(text)
    _require(str(value) == text, "noncanonical rational")
    return value


def _vector(values):
    _require(type(values) is list and len(values) == 3, "expected three coordinates")
    return tuple(map(_number, values))


def _dot(u, v):
    return sum(a * b for a, b in zip(u, v, strict=True))


def _cross(u, v):
    x, y, z = u
    a, b, c = v
    return y * c - z * b, z * a - x * c, x * b - y * a


def _sqrt_interval(x):
    """Enclose sqrt(x) at 20 fractional bits, collapsing rational roots."""
    _require(x >= 0, "negative radicand")
    n, d = x.numerator, x.denominator
    a, b = isqrt(n), isqrt(d)
    if a * a == n and b * b == d:
        return Q(a, b), Q(a, b)
    scale = 1 << 20
    k = isqrt(n * scale**2 // d)
    return Q(k, scale), Q(k + 1, scale)


def conic(mu, r, v):
    """Certify a nonradial state with a positive rational distance to the focus."""
    mu, r, v = _exact(mu), _state_vector(r), _state_vector(v)
    _require(mu > 0, "expected a positive gravitational parameter")
    radius, upper = _sqrt_interval(_dot(r, r))
    _require(radius == upper and radius > 0, "need a positive rational radius")
    h = _cross(r, v)
    energy = _dot(v, v) / 2 - mu / radius
    lrl = [u - mu * x / radius for u, x in zip(_cross(v, h), r, strict=True)]
    family = "elliptic" if energy < 0 else "parabolic" if energy == 0 else "hyperbolic"
    return _certificate(
        kind="conic", mu=str(mu), r=list(map(str, r)), v=list(map(str, v)),
        radius=str(radius), h=list(map(str, h)), energy=str(energy),
        a=str(-mu / (2 * energy)) if energy < 0 else None,
        A=list(map(str, lrl)), e2=str(_dot(lrl, lrl) / mu**2), family=family,
    )


def _verify_conic(rec):
    mu, radius, energy, e2 = map(_number, (rec["mu"], rec["radius"], rec["energy"], rec["e2"]))
    r, v, h, lrl = map(_vector, (rec["r"], rec["v"], rec["h"], rec["A"]))
    _require(mu > 0 and radius > 0 and radius**2 == _dot(r, r), "invalid central field")
    h2, v2, rv = _dot(h, h), _dot(v, v), _dot(r, v)
    _require(h2 > 0 and h == _cross(r, v), "invalid angular momentum")
    _require(2 * energy == v2 - 2 * mu / radius, "invalid energy")
    if energy < 0:
        a = _number(rec["a"])
        _require(a > 0 and v2 == mu * (2 / radius - 1 / a), "vis-viva mismatch")
        _require(rec["family"] == "elliptic" and 0 <= e2 < 1, "invalid ellipse")
    else:
        _require(rec["a"] is None, "semi-major axis reserved for ellipses")
        if energy == 0:
            _require(rec["family"] == "parabolic" and e2 == 1, "invalid parabola")
        else:
            _require(rec["family"] == "hyperbolic" and e2 > 1, "invalid hyperbola")
    # The triple product checks direction, even for a norm-preserving forgery.
    expected = tuple(x * (v2 - mu / radius) - u * rv for x, u in zip(r, v, strict=True))
    _require(_dot(lrl, h) == 0, "LRL is not perpendicular to angular momentum")
    _require(_dot(lrl, lrl) == mu**2 + 2 * energy * h2 == mu**2 * e2, "LRL norm mismatch")
    _require(lrl == expected, "LRL direction mismatch")


def third_law(mu, a1, a2):
    """Compare normalized period squares for two distinct semi-major axes."""
    mu, a1, a2 = _pair(mu, a1, a2)
    # Circular reference orbits have speed squared mu/a.
    return _certificate(
        kind="third_law", mu=str(mu), a1=str(a1), a2=str(a2),
        period1_sq=str(a1**2 / (mu / a1)), period2_sq=str(a2**2 / (mu / a2)),
    )


def _verify_third_law(rec):
    mu, a1, a2, t1, t2 = (_number(rec[k]) for k in ("mu", "a1", "a2", "period1_sq", "period2_sq"))
    _require(min(mu, a1, a2) > 0 and a1 != a2, "invalid comparison orbits")
    _require(mu * t1 == a1**3 and mu * t2 == a2**3, "period normalization")
    _require(t1 * a2**3 == t2 * a1**3, "third-law ratio")


def _budget(c1, t1, c2, t2):
    # Endpoint impulses are absolute speed differences for tangential burns.
    lower = upper = Q(0)
    for circular, transfer in ((c1, t1), (c2, t2)):
        big, small = max(circular, transfer), min(circular, transfer)
        big_lo, big_hi = _sqrt_interval(big)
        small_lo, small_hi = _sqrt_interval(small)
        lower += max(0, big_lo - small_hi)
        upper += big_hi - small_lo
    return lower**2, upper**2


def hohmann(mu, r1, r2):
    """Enclose the square of the total two-burn speed change, in either direction."""
    mu, r1, r2 = _pair(mu, r1, r2)
    a = (r1 + r2) / 2
    c1, c2 = mu / r1, mu / r2
    t1, t2 = c1 * r2 / a, c2 * r1 / a
    lo, hi = _budget(c1, t1, c2, t2)
    return _certificate(
        kind="hohmann", mu=str(mu), r1=str(r1), r2=str(r2), a=str(a),
        circular1_sq=str(c1), transfer1_sq=str(t1), circular2_sq=str(c2),
        transfer2_sq=str(t2), dv_sq_lower=str(lo), dv_sq_upper=str(hi),
    )


def _verify_hohmann(rec):
    mu, r1, r2, a = (_number(rec[k]) for k in ("mu", "r1", "r2", "a"))
    _require(min(mu, r1, r2) > 0 and r1 != r2 and 2 * a == r1 + r2, "invalid transfer")
    c1, t1, c2, t2 = (_number(rec[k]) for k in
                      ("circular1_sq", "transfer1_sq", "circular2_sq", "transfer2_sq"))
    for radius, circular, transfer in ((r1, c1, t1), (r2, c2, t2)):
        _require(circular * radius == mu, "invalid circular speed")
        _require(transfer == mu * (2 / radius - 1 / a), "invalid transfer speed")
    _require(t1 * r1**2 == t2 * r2**2, "transfer angular momentum")
    bounds = _number(rec["dv_sq_lower"]), _number(rec["dv_sq_upper"])
    _require(bounds == _budget(c1, t1, c2, t2), "invalid impulse budget")


def triangular(mu, point):
    """Certify a triangular equilibrium and its planar linear stability."""
    mu = _exact(mu)
    _require(point in ("L4", "L5"), "invalid point")
    sign = 1 if point == "L4" else -1
    product = mu * (1 - mu)
    discriminant = 1 - 27 * product
    return _certificate(
        kind="cr3bp", mu=str(mu), point=point,
        x=str(Q(1, 2) - mu), y_sqrt3=str(Q(sign, 2)), jacobi=str(3 - product),
        uxx="3/4", uxy_sqrt3=str(sign * Q(3, 4) * (1 - 2 * mu)), uyy="9/4",
        c2="1", c0=str(27 * product / 4), discriminant=str(discriminant),
        stability="stable" if discriminant > 0 else "unstable",
    )


def _verify_triangular(rec):
    mu, x, y = (_number(rec[k]) for k in ("mu", "x", "y_sqrt3"))
    _require(0 < mu <= Q(1, 2), "invalid mass ratio")
    _require(y != 0 and rec["point"] == ("L4" if y > 0 else "L5"), "invalid point")
    # Coordinates in the rotating frame. The physical ordinate is y*sqrt(3).
    y2 = 3 * y**2
    gx, gy = x, y
    uxx, uxy, uyy = Q(1), Q(0), Q(1)
    jacobi = x**2 + y2
    for mass, dx in ((1 - mu, x + mu), (mu, x + mu - 1)):
        _require(dx**2 + y2 == 1, "nonunit primary distance")
        # With both distances unity, all inverse powers drop out.
        gx -= mass * dx
        gy -= mass * y
        uxx += mass * (3 * dx**2 - 1)
        uxy += mass * 3 * dx * y
        uyy += mass * (3 * y2 - 1)
        jacobi += 2 * mass
    # Zero velocity and zero acceleration give a constant solution for all time.
    _require(gx == gy == 0, "unbalanced rotating-frame force")
    _require(_number(rec["jacobi"]) == jacobi == 3 - mu * (1 - mu), "Jacobi mismatch")
    hessian = tuple(_number(rec[k]) for k in ("uxx", "uxy_sqrt3", "uyy"))
    _require(hessian == (uxx, uxy, uyy), "Hessian mismatch")
    # det(lambda^2 I + Coriolis*lambda - Hessian) = lambda^4 + c2*lambda^2 + c0
    c2, c0 = 4 - uxx - uyy, uxx * uyy - 3 * uxy**2
    _require(_number(rec["c2"]) == c2 == 1 and _number(rec["c0"]) == c0 > 0,
             "invalid characteristic polynomial")
    disc = c2**2 - 4 * c0
    _require(_number(rec["discriminant"]) == disc == 1 - 27 * mu * (1 - mu),
             "invalid Gascheau-Routh discriminant")
    _require(disc != 0 and rec["stability"] == ("stable" if disc > 0 else "unstable"),
             "invalid linear stability")


_SCHEMAS = {
    "conic": (_verify_conic, "mu r v radius h energy a A e2 family"),
    "third_law": (_verify_third_law, "mu a1 a2 period1_sq period2_sq"),
    "hohmann": (_verify_hohmann, "mu r1 r2 a circular1_sq transfer1_sq circular2_sq "
                 "transfer2_sq dv_sq_lower dv_sq_upper"),
    "cr3bp": (_verify_triangular, "mu point x y_sqrt3 jacobi uxx uxy_sqrt3 uyy c2 c0 "
               "discriminant stability"),
}


def verify(record):
    """Check one certificate, raising ValueError on malformed or false claims."""
    _require(type(record) is dict, "expected record")
    kind = record.get("kind")
    _require(type(kind) is str and kind in _SCHEMAS, "unknown orbital certificate")
    check, keys = _SCHEMAS[kind]
    _require(record.keys() == {"kind", *keys.split()}, "incorrect record fields")
    check(record)
    return True


def records():
    """Sample the same orbital elements at several rational true anomalies."""
    # Each pair of axes is an orthonormal basis of an orbital plane.
    frames = (
        (Q(1), Q(1), (Q(1), Q(0), Q(0)), (Q(0), Q(1), Q(0))),
        (Q(3, 2), Q(2), (Q(1, 3), Q(2, 3), Q(2, 3)), (Q(2, 3), Q(1, 3), Q(-2, 3))),
    )
    angles = ((Q(1), Q(0)), (Q(0), Q(1)), (Q(3, 5), Q(4, 5)), (Q(-5, 13), Q(-12, 13)))
    for mu, momentum, ex, ey in frames:
        for e in (Q(0), Q(1, 2), Q(3, 4), Q(1), Q(3, 2), Q(2)):
            for c, s in angles:
                radius = momentum**2 / (mu * (1 + e * c))
                r = [radius * (c * x + s * y) for x, y in zip(ex, ey, strict=True)]
                v = [mu / momentum * ((e + c) * y - s * x) for x, y in zip(ex, ey, strict=True)]
                yield conic(mu, r, v)
    for mu, inner, outer in ((Q(1), Q(1), Q(49)), (Q(1), Q(1), Q(2)),
                             (Q(3, 2), Q(2, 3), Q(5, 2)), (Q(5), Q(3), Q(7))):
        yield third_law(mu, inner, outer)
        yield hohmann(mu, inner, outer)
        yield hohmann(mu, outer, inner)
    for mu in (Q(1, 1000), Q(3, 247), Q(1, 30), Q(3852, 100000), Q(3853, 100000),
               Q(1, 20), Q(1, 10), Q(1, 2)):
        for point in ("L4", "L5"):
            yield triangular(mu, point)
