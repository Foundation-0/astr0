"""Check certificates by independent identities. No imports from the producer."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from math import comb, factorial
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent


class Rejected(ValueError):
    """A proof obligation or format check failed."""


def require(ok, reason):
    if not ok:
        raise Rejected(reason)


def sign(q):
    return int(q > 0) - int(q < 0)


class Poly:
    """Sparse Q-polynomials. Each monomial is a sorted string of variable letters."""

    def __init__(self, terms):
        self.terms = {m: Q(v) for m, v in terms.items() if v}

    @staticmethod
    def lift(value):
        return value if isinstance(value, Poly) else Poly({"": value})

    def __eq__(self, other):
        return self.terms == self.lift(other).terms

    def __add__(self, other):
        result = self.terms.copy()
        for m, v in self.lift(other).terms.items():
            result[m] = result.get(m, 0) + v
        return Poly(result)

    __radd__ = __add__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        result = {}
        rhs = self.lift(other)
        for a, u in self.terms.items():
            for b, v in rhs.terms.items():
                m = "".join(sorted(a + b))
                result[m] = result.get(m, 0) + u * v
        return Poly(result)

    __rmul__ = __mul__

    def __truediv__(self, divisor):
        return self * Q(1, divisor)

    def __pow__(self, exponent):
        require(type(exponent) is int and exponent >= 0, "polynomial exponent")
        result = Poly.lift(1)
        for _ in range(exponent):
            result *= self
        return result

    def diff(self, letter="x"):
        return Poly({m.replace(letter, "", 1): v * m.count(letter)
                     for m, v in self.terms.items() if letter in m})

    def at(self, x):
        require(all(m == "x" * len(m) for m in self.terms), "univariate evaluation")
        return sum((v * x**len(m) for m, v in self.terms.items()), Q(0))

    def integral(self):
        """Integrate in x over [0, 1], leaving other variables formal."""
        result = Poly({})
        for m, v in self.terms.items():
            result += Poly({m.replace("x", ""): v / (1 + m.count("x"))})
        return result

    def positive(self):
        """Sufficient for strict positivity on the nonnegative orthant."""
        return self.terms.get("", 0) > 0 and all(v > 0 for v in self.terms.values())


def variables(names):
    return (Poly({letter: 1}) for letter in names)


X, = variables("x")
T = 1 - X**2 / 6
D = 3 + X**2
# u = 3/D. The following are the numerators over D^2 and D^3 respectively.
DU = -3 * D.diff()
DDU = DU.diff()*D - 2*DU*D.diff()


def universal_analytic():
    require(T.at(0) == 1 and T.diff().at(0) == 0, "regular constant-density center")
    require((X**2*T.diff()).diff() + X**2 == 0, "constant-density ODE")
    require(X*T.diff() == 2*(T - 1), "constant-density slope identity")
    require(D.positive() and D.at(0) == 3 and DU.at(0) == 0, "regular positive u")

    # Multiply the Plummer ODE by 4 u^(3/2) D^4. This also clears x at zero.
    residual = X**2 * (6*DDU - DU**2) + 12*X*DU*D + 4*X**2*3**4
    require(residual == 0, "Plummer ODE in Q[x]")
    # m^2 = x^4 u'^2/(4u) = B/D^3. Compare top coefficients and differentiate.
    b = X**4 * DU**2 / 12
    require(b == 3*X**6 and (3*D**3 - b).positive(), "strict mass bound")
    require(b.diff()*D - 3*b*D.diff() == 54*X**5, "increasing squared mass")
    require(-DU == 6*X, "positive branch of mass for x > 0")


def universal_mechanics():
    n, y, v, h, w = variables("nyvhw")
    # y = theta, v = y', w = y^n, h = y^(n+1). Differentiate 2(n+1)F
    # with x d/dx to remove the coordinate singularity in v'.
    f = (n+1)*(X**3*v**2 + X**2*y*v) + 2*X**3*h
    df = (X*f.diff() + X*v*f.diff("y") - (2*v + X*w)*f.diff("v")
          + X*(n+1)*w*v*f.diff("h"))
    require(df - (5-n)*X**3*h == (n+1)*X**3*(h-y*w), "Pohozaev identity")

    # In units GM^2/R, solve the virial and integrated enthalpy equations.
    # The pressure integral has numerator 1 and common denominator 5-n.
    denom = 5 - n
    p, omega, thermal = 1, -3, n
    require(3*p + omega == 0 and (n+1)*p + 2*omega == -denom, "binding energy")
    require(thermal + omega == -(3-n), "total energy")
    require(3*(thermal + omega) == (3*(n+1) - 4*n)*omega, "gamma form")
    # Scale E(lambda) = U lambda^(-3/n) + Omega lambda^(-1).
    require(-3*thermal - n*omega == 0, "stationary under homology")
    require(3*(3+n)*thermal + 2*n**2*omega == 3*n*(3-n), "second variation")
    # Clear 2n in the log derivatives with respect to central density.
    mass, radius = 3-n, 1-n
    require(mass == 2*n + 3*radius, "mass from density and volume")
    require((n-1)*mass + (3-n)*radius == 0, "mass-radius invariant")

    # m/M = x^3(5-3 b x^2)/(5-3 b) for rho proportional to 1-b x^2.
    b, = variables("b")
    a = 5 - 3*b*X**2
    pressure = (2*X*a*(3*a + X*a.diff())).integral()
    require(pressure - 3*(5-3*b)**2 == 6*b*(5-2*b), "pressure excess")
    require((2*X).integral() == 1 and (6*X).integral() == 3, "pressure bounds")


def radial_variation():
    # Write e = eta, d = eta', p = pressure, q = pressure', g = gamma.
    # J'(0), J''(0) for J(t) = (1 + t e)^2 (1 + t (e + x d)).
    e, d, p, q, g = variables("edpqg")
    j1, j2 = 3*e + X*d, 6*e**2 + 4*X*e*d
    raw = X**2*(p*(g*j1**2 - j2) + 2*X*q*e**2)
    reduced = g*p*X**4*d**2 - (3*g-4)*X**3*q*e**2
    # The integrands differ by a total derivative with zero boundary values.
    boundary = (3*g-2)*X**3*p*e**2
    derivative = boundary.diff() + q*boundary.diff("p") + d*boundary.diff("e")
    require(raw - reduced == derivative, "radial second variation")


def check_constants(i, row):
    z, slope, ratio = row["surface2"], row["scaled_slope"], row["density_ratio"]
    require(z == 6 and 1 - z/6 == 0 and slope == -z/3 == -2, "surface data")
    require(3*slope*ratio == -z and ratio == 1, "central to mean density")
    require(row["mass_limit2"] == 3, "squared mass at infinity")
    # Integral of sin^4(t) cos^2(t) on [0, pi/2], divided by pi.
    wallis = Q(1, 2)
    for j in (2, 4):
        wallis *= Q(j-1, j)
    require(row["plummer_omega_pi"] == -3*(wallis - wallis*Q(5, 6)), "Plummer energy")
    require(row["pressure_bound"] == 1, "pressure floor")


def check_analytic(i, row):
    x = row["x"]
    require(8*x == i, "radial grid")
    require((row["t0"], row["d0"], row["dd0"]) ==
            (T.at(x), T.diff().at(x), T.diff().diff().at(x)), "sphere samples")
    u, du, ddu = row["u"], row["du"], row["ddu"]
    d = D.at(x)
    require(u*d == 3 and du*d**2 == DU.at(x) and ddu*d**3 == DDU.at(x),
            "rational derivatives")
    require(x**2*(2*u*ddu - du**2 + 4*u**4) + 4*x*u*du == 0, "sample ODE")
    require(4*u*row["mass2"] == x**4*du**2 and 0 <= row["mass2"] < 3, "sample mass")


INDICES = (0, 1, Q(3, 2), 2, 3, 4, 5)


def check_series(i, row):
    n, a = row["n"], row["a"]
    require(n == INDICES[i] and len(a) == (17 if n == 1 else 10), "series shape")
    require(a[:4] == [1, Q(-1, 6), n/120, -n*(8*n-5)/15120], "central expansion")
    for k, value in enumerate(a):
        if n == 0:
            require(value == T.terms.get("x" * (2*k), 0), "sphere coefficients")
        if n == 1:
            require(value*factorial(2*k+1) == (-1)**k, "sinc coefficients")
        if n == 5:
            require(value*(-12)**k == comb(2*k, k), "Plummer coefficients")

    # Expand (1+Z)^n directly, using truncated Cauchy products in z = x^2.
    # The last a supplies two derivatives but is unnecessary in the source.
    size = len(a)-1
    source = [Q(0)] * size
    power = [Q(1)] + [Q(0)]*(size-1)
    choose = Q(1)
    for j in range(size):
        for k in range(j, size):
            source[k] += choose*power[k]
        choose *= (n-j)/(j+1)
        power = [sum((power[k-r]*a[r] for r in range(1, k+1)), Q(0))
                 for k in range(size)]
    for k, coefficient in enumerate(source):
        require((2*k+2)*(2*k+3)*a[k+1] + coefficient == 0, f"ODE at degree {2*k}")
        if n == 1:
            require(coefficient == a[k], "linear source")


def sinc_interval(i, row):
    x, lower, upper = row["x"], row["lower"], row["upper"]
    # theta'/x has decreasing alternating magnitudes, first ratio x^2/10.
    # The first two terms already give a strictly negative upper bound.
    require(x > 0 and x*x < 10 and -Q(1, 3) + x*x/30 < 0, "first-root interval")
    term = total = Q(1)
    for k in range(1, 17):
        term *= -x*x / (2*k*(2*k+1))
        total += term
    require(upper == total and lower == total-term, "sinc enclosures")
    require(0 < lower < upper if i == 0 else lower < upper < 0, "strict root bracket")


def check_bracket(i, row):
    require(100000*row["x"] == 314159+i, "bracket endpoint")
    sinc_interval(i, row)


def round32(value):
    """Round a rational to binary32 using exact integer ties-to-even arithmetic."""
    if not value:
        return Q(0)
    x = abs(value)
    e = x.numerator.bit_length() - x.denominator.bit_length()
    if x < Q(2)**e:
        e -= 1
    spacing = Q(2)**max(e-23, -149)
    units = round(x / spacing)
    require(units*spacing < 2**128, "overflow in witness")
    return sign(value)*units*spacing


def check_float(i, row):
    # Exactly adjacent normal inputs with exponent 1 and 23 explicit fraction bits.
    x = row["x"]
    require(x*2**22 == 13176794+i and round32(x) == x, "binary32 input")
    sinc_interval(i, row)
    q = round32(-x*x)
    p = total = Q(1)
    for k in range(1, 17):
        coefficient = round32(Q(1, factorial(2*k+1)))
        term = round32(round32(q*coefficient)*p)
        total = round32(total + term)
        p = round32(p*q)
    require(row["rounded"] == total and total*row["lower"] < 0, "wrong-sign witness")


def check_compact(i, row):
    n = row["n"]
    w, u, e = row["omega"], row["thermal"], row["energy"]
    require(n*8 == i and 0 <= n < 5, "compact index")
    pressure = -w/3
    require(pressure > 0 and (n+1)*pressure + 2*w == -1, "integrated enthalpy")
    require(u == n*pressure and e == u+w and (5-n)*e == n-3, "energy balance")
    stability = row["stability"]
    require(stability == sign(3-n) == -sign(e), "binding side")
    gamma, c = row["gamma"], row["curvature"]
    m, r = row["mass_exp"], row["radius_exp"]
    if not n:
        require((gamma, c, m, r) == (None,)*4 and e == Q(-3, 5), "incompressible limit")
        return
    require(None not in (gamma, c, m, r), "missing compact parameter")
    require(n*(gamma-1) == 1, "adiabatic index")
    b = 3*(gamma-1)
    require(e*b == (3*gamma-4)*w and -b*u-w == 0, "virial stationarity")
    require(c == b*(b+1)*u + 2*w == -(3*gamma-4)*w, "curvature")
    require(sign(c) == sign(3*gamma-4) == stability, "stability boundary")
    require(2*r == gamma-2 and m == 1+3*r, "hydrostatic exponents")
    require((n-1)*m + (3-n)*r == 0, "homology")
    if n == 1:
        require(r == 0 and m == 1, "fixed radius")
    if n == Q(3, 2):
        require(m + 3*r == 0 and r < 0 < m, "inverse cube root")
    if n == 3:
        require(m == 0 and r < 0 and e == c == 0, "fixed marginal mass")


def check_obstruction(i, row):
    n, d, f = row["n"], row["pole"], row["pohozaev"]
    require(n*8 == 40+i, "noncompact index")
    require(d+n == 5 and 2*(n+1)*f == d, "Pohozaev derivative coefficient")
    require(d == f == 0 if i == 0 else d < 0 and f < 0, "surface obstruction")


def check_pressure(i, row):
    b, pc = row["b"], row["pc"]
    require(8*b == i, "density profile")
    require((pc-3)*(5-3*b)**2 == 6*b*(5-2*b), "integrated central pressure")
    require(pc == 3 if i == 0 else pc > 3, "monotone pressure bound")


# Fixed schemas also pin row order and all grid points, independently of the hashes.
TABLES = {
    "analytic": (129, "x t0 d0 dd0 u du ddu mass2", check_analytic),
    "binary32": (2, "x lower upper rounded", check_float),
    "bracket": (2, "x lower upper", check_bracket),
    "compact": (40, "n gamma omega thermal energy curvature stability mass_exp radius_exp",
                check_compact),
    "constants": (1, "surface2 scaled_slope density_ratio mass_limit2 plummer_omega_pi "
                  "pressure_bound", check_constants),
    "obstruction": (25, "n pole pohozaev", check_obstruction),
    "pressure": (9, "b pc", check_pressure),
    "series": (7, "n a", check_series),
}


def rational(value):
    require(type(value) is str and re.fullmatch(r"-?[0-9]+(?:/[0-9]+)?", value),
            "integer or rational string required")
    try:
        result = Q(value)
    except (ValueError, ZeroDivisionError) as exc:
        raise Rejected("invalid rational") from exc
    require(str(result) == value, "unreduced or noncanonical rational")
    return result


def check_row(table, i, raw):
    count, fields, test = TABLES[table]
    require(0 <= i < count and type(raw) is dict and raw.keys() == set(fields.split()),
            "wrong row schema")
    row = {}
    for key, value in raw.items():
        if key == "a":
            require(type(value) is list, "coefficient vector")
            row[key] = [rational(v) for v in value]
        elif key == "stability":
            require(type(value) is int, "integer sign")
            row[key] = value
        elif i == 0 and key in ("gamma", "curvature", "mass_exp", "radius_exp"):
            require(value is None, "undefined at zero index")
            row[key] = None
        else:
            row[key] = rational(value)
    test(i, row)


def parse(table, content):
    try:
        lines = content.decode("ascii").splitlines(keepends=True)
        require(len(lines) == TABLES[table][0], f"{table} row count")
        records = [json.loads(line) for line in lines]
    except (UnicodeError, json.JSONDecodeError) as exc:
        raise Rejected(f"{table} invalid JSONL") from exc
    for i, (line, record) in enumerate(zip(lines, records)):
        try:
            canonical = json.dumps(record, separators=(",", ":"), sort_keys=True)
            require(line == canonical + "\n", "noncanonical JSONL")
            check_row(table, i, record)
        except Rejected as exc:
            raise Rejected(f"{table} line {i+1} failed {exc}") from exc
    return records


def integrity(files, manifest):
    require(files.keys() == TABLES.keys(), "dataset inventory")
    sums = "".join(f"{sha256(files[name]).hexdigest()}  data/{name}.jsonl\n"
                   for name in sorted(TABLES))
    require(sums.encode("ascii") == manifest, "SHA256SUMS mismatch")


def expect_rejection(check, *args):
    try:
        check(*args)
    except Rejected:
        return 1
    raise Rejected(f"mutation escaped {check.__name__}")


def row_mutants(raw):
    # Change every scalar leaf once. Keep rational mutations canonical.
    for key, value in raw.items():
        if type(value) is list:
            for j, term in enumerate(value):
                changed = value.copy()
                changed[j] = str(Q(term) + 1)
                yield {**raw, key: changed}
            yield {**raw, key: value[:-1]}
        elif type(value) is str:
            yield {**raw, key: str(Q(value) + 1)}
        elif value is None:
            yield {**raw, key: "0"}
        else:
            yield {**raw, key: value + 1}
            yield {**raw, key: bool(value)}
    yield {k: raw[k] for k in list(raw)[1:]}
    yield {**raw, "extra": "1"}


def main():
    universal_analytic()
    universal_mechanics()
    radial_variation()
    files = {p.stem: p.read_bytes() for p in (ROOT / "data").glob("*.jsonl")}
    manifest = (ROOT / "SHA256SUMS").read_bytes()
    integrity(files, manifest)
    mutations = expect_rejection(integrity, files, manifest[1:])
    mutations += expect_rejection(integrity, {**files, "extra": b""}, manifest)
    rows = 0
    for table, content in sorted(files.items()):
        records = parse(table, content)
        rows += len(records)
        # Bypass the hash check here to exercise the mathematics directly.
        for i, record in enumerate(records):
            for mutant in row_mutants(record):
                mutations += expect_rejection(check_row, table, i, mutant)
        lines = content.splitlines(keepends=True)
        first = next(iter(records[0]))
        duplicate = ('{"' + first + '":0,').encode("ascii") + content[1:]
        for altered in (content[:-1], content + lines[-1], content[len(lines[0]):],
                        b" " + content, b"{" + content, duplicate):
            mutations += expect_rejection(parse, table, altered)
        if len(lines) > 1:
            mutations += expect_rejection(parse, table, b"".join(reversed(lines)))
        mutations += expect_rejection(integrity, {**files, table: content + b" "}, manifest)
    for invalid in ("0/1", "1/0", "01", "0.5", "1e9", 1, True, None):
        mutations += expect_rejection(rational, invalid)
    equations = sum(16 if n == 1 else 9 for n in INDICES)
    print(f"exact rows={rows} indices={len(INDICES)} series_residuals={equations} "
          f"binary32_reversals=2 mutations={mutations} PASS")


if __name__ == "__main__":
    try:
        main()
    except (OSError, Rejected) as error:
        raise SystemExit(f"FAIL {error}") from error
