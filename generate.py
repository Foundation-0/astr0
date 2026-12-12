"""Generate exact rational certificates and two binary32 counterexamples."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import factorial
from pathlib import Path
import struct


ROOT = Path(__file__).resolve().parent


def series():
    # z = xi^2, A = theta and B = A^n. Compare z^j in z A B' = n z A' B.
    for n in map(Q, ("0", "1", "3/2", "2", "3", "4", "5")):
        a = [Q(1)]
        b = [Q(1)]
        # One extra coefficient supplies the second derivative at the last degree.
        for j in range(16 if n == 1 else 9):
            if j:
                b.append(sum(((n + 1) * i - j) * a[i] * b[j - i]
                             for i in range(1, j + 1)) / j)
            a.append(-b[j] / ((2 * j + 2) * (2 * j + 3)))
        yield dict(n=n, a=a)


def analytic():
    for j in range(129):
        x = Q(j, 8)
        d = 3 + x*x
        yield dict(x=x, t0=1 - x*x/6, d0=-x/3, dd0=Q(-1, 3),
                   u=3/d, du=-6*x/d**2, ddu=18*(x*x - 1)/d**3,
                   mass2=3*x**6/d**3)


def sinc_bounds(x):
    # The alternating tail decreases from k = 1 since x^2 < 20.
    if not 0 < x*x < 20:
        raise ValueError("outside the decreasing-tail interval")
    lower = sum((-x*x)**k / factorial(2*k + 1) for k in range(16))
    return dict(x=x, lower=lower, upper=lower + x**32 / factorial(33))


def bracket():
    for j in (314159, 314160):
        yield sinc_bounds(Q(j, 100000))


def binary32():
    def f(value):
        return struct.unpack(">f", struct.pack(">f", value))[0]

    # Inputs straddle the first positive zero with no input conversion error.
    for bits in (0x40490FDA, 0x40490FDB):
        x = struct.unpack(">f", struct.pack(">I", bits))[0]
        q = f(-x*x)
        p = s = 1.0
        for k in range(1, 17):
            # Multiply the first factor of -x^2 into the reciprocal factorial,
            # then apply the accumulated power (-x^2)^(k-1).
            c = f(1 / factorial(2*k + 1))
            t = f(f(q*c) * p)
            s = f(s + t)
            p = f(p*q)
        bounds = sinc_bounds(Q(x))
        if not (s < 0 < bounds["lower"] or bounds["upper"] < 0 < s):
            raise ValueError("expected strict sign reversal")
        yield dict(bounds, rounded=Q(s))


def compact():
    # Normalize all energies by GM^2/R. At n=0 keep the limiting energy,
    # leaving gamma, curvature and central-density powers undefined.
    for j in range(40):
        n = Q(j, 8)
        omega = -3 / (5 - n)
        thermal = -n * omega / 3
        gamma = 1 + 1/n if n else None
        yield dict(n=n, gamma=gamma, omega=omega, thermal=thermal,
                   energy=thermal + omega,
                   curvature=(4 - 3*gamma) * omega if n else None,
                   stability=int(n < 3) - int(n > 3),
                   mass_exp=(3 - n)/(2*n) if n else None,
                   radius_exp=(1 - n)/(2*n) if n else None)


def obstruction():
    # The coefficient of xi^2 theta^(n+1) in the Pohozaev derivative.
    for j in range(40, 65):
        n = Q(j, 8)
        yield dict(n=n, pole=5 - n, pohozaev=3/(n + 1) - Q(1, 2))


def pressure():
    # y = r/R. Integrate (y/3 - b y^3/5)(1 - b y^2) on [0, 1].
    for j in range(9):
        b = Q(j, 8)
        mass = Q(1, 3) - b/5
        integral = Q(1, 6) - 2*b/15 + b*b/30
        yield dict(b=b, pc=2*integral / mass**2)


def constants():
    surface2 = Q(6)
    scaled_slope = -surface2/3
    yield dict(surface2=surface2, scaled_slope=scaled_slope,
               density_ratio=-surface2/(3*scaled_slope),
               mass_limit2=Q(3), plummer_omega_pi=Q(-3, 32),
               pressure_bound=Q(1))


def encode_rational(value):
    if isinstance(value, Q):
        return str(value)
    raise TypeError("unrecognized certificate value")


def render():
    files = {}
    for produce in (analytic, binary32, bracket, compact, constants,
                    obstruction, pressure, series):
        path = f"data/{produce.__name__}.jsonl"
        lines = (json.dumps(row, sort_keys=True, separators=(",", ":"),
                            default=encode_rational, allow_nan=False) + "\n"
                 for row in produce())
        files[path] = "".join(lines).encode("ascii")
    manifest = "".join(f"{sha256(files[path]).hexdigest()}  {path}\n"
                       for path in sorted(files))
    files["SHA256SUMS"] = manifest.encode("ascii")
    return files


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true",
                        help="regenerate in memory and compare every byte")
    options = parser.parse_args()
    files = render()
    if options.check:
        extras = {path.relative_to(ROOT).as_posix()
                  for path in (ROOT / "data").glob("*.jsonl")} - files.keys()
        changed = {name for name, content in files.items()
                   if not (ROOT / name).is_file() or
                   (ROOT / name).read_bytes() != content}
        if extras or changed:
            raise SystemExit("Certificate mismatch in " + ", ".join(sorted(extras | changed)))
    else:
        (ROOT / "data").mkdir(exist_ok=True)
        for name, content in files.items():
            (ROOT / name).write_bytes(content)
    rows = sum(content.count(b"\n") for name, content in files.items()
               if name.endswith(".jsonl"))
    action = "Matched" if options.check else "Wrote"
    print(f"{action} {rows} rows in {len(files) - 1} datasets and SHA256SUMS")


if __name__ == "__main__":
    main()
