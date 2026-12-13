"""Regression tests for the orbital certificates, including coherent forgeries."""

import sys
import unittest
from fractions import Fraction as Q
from functools import cache
from math import isqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import orbits


@cache
def _records():
    return tuple(orbits.records())


def _rows(kind):
    return [record for record in _records() if record["kind"] == kind]


class OrbitTests(unittest.TestCase):
    def test_all_certificates(self):
        rows = _records()
        self.assertEqual(len(rows), 76)
        for row in rows:
            with self.subTest(record=row):
                self.assertTrue(orbits.verify(row))

    def test_custom_rational_states(self):
        row = orbits.conic(1, (1, 0, 0), [Q(1, 2), Q(1, 2), 0])
        self.assertEqual(row["A"], ["-3/4", "-1/4", "0"])
        self.assertEqual(row["e2"], "5/8")
        self.assertEqual(row["a"], "2/3")
        self.assertEqual(orbits.third_law(3, 2, 3)["period1_sq"], "8/3")
        self.assertEqual(orbits.triangular(Q(1, 4), "L5")["jacobi"], "45/16")
        close = orbits.hohmann(1, 1, 1 + Q(1, 10**10))
        self.assertEqual(close["dv_sq_lower"], "0")
        self.assertGreater(Q(close["dv_sq_upper"]), 0)

    def test_invalid_constructor_arguments(self):
        cases = (
            (orbits.conic, (1, [1, 1, 0], [0, 1, 0])),
            (orbits.conic, (1, [1, 0, 0], [1, 0, 0])),
            (orbits.conic, (1, [1, 0], [0, 1, 0])),
            (orbits.third_law, (True, 1, 3)),
            (orbits.hohmann, ("1", 1, 3)),
            (orbits.hohmann, (1, 1, 1)),
            (orbits.triangular, (Q(1, 10), "L3")),
            (orbits.triangular, (Q(3, 4), "L5")),
        )
        for constructor, args in cases:
            with self.assertRaises(ValueError):
                constructor(*args)

    def test_invariants_at_distinct_anomalies(self):
        groups = {}
        for row in _rows("conic"):
            groups.setdefault((row["mu"], row["e2"]), []).append(row)
        self.assertEqual(len(groups), 12)
        for group in groups.values():
            self.assertEqual(len({tuple(row["r"]) for row in group}), 4)
            for name in ("energy", "a", "h", "A", "family"):
                self.assertTrue(all(row[name] == group[0][name] for row in group))

    def test_inclined_parabola(self):
        row = next(r for r in _rows("conic") if r["mu"] == "3/2" and r["e2"] == "1")
        self.assertEqual(row["h"], ["-4/3", "4/3", "-2/3"])
        self.assertEqual(row["A"], ["1/2", "1", "1"])
        self.assertEqual(row["energy"], "0")
        self.assertIsNone(row["a"])

    def test_forged_lrl_norm_and_direction(self):
        row = next(r for r in _rows("conic") if r["mu"] == "1" and r["e2"] == "1/4")
        for candidate, reason in ((["1", "0", "0"], "norm"),
                                  (["-1/2", "0", "0"], "direction"),
                                  (["0", "0", "1/2"], "perpendicular")):
            with self.assertRaisesRegex(ValueError, reason):
                orbits.verify(dict(row, A=candidate))

    def test_reject_radial_collision_orbit(self):
        # A radial state can have e²=1 without being a parabola.
        row = dict(kind="conic", mu="1", r=["1", "0", "0"], v=["1", "0", "0"],
                   radius="1", h=["0", "0", "0"], energy="-1/2", a="1",
                   A=["-1", "0", "0"], e2="1", family="elliptic")
        with self.assertRaisesRegex(ValueError, "angular momentum"):
            orbits.verify(row)

    def test_noncanonical_rationals(self):
        row = _rows("conic")[0]
        for value in ("1/0", "1/1", "2/2", " 1", "1e1000000000", "1.0", "1" * 257, True, 1):
            with self.assertRaises(ValueError):
                orbits.verify(dict(row, mu=value))

    def test_third_law_needs_physical_scale(self):
        row = _rows("third_law")[0]
        # Doubling both period squares preserves their ratio.
        stretched = {k: str(2 * Q(row[k])) for k in ("period1_sq", "period2_sq")}
        with self.assertRaisesRegex(ValueError, "normalization"):
            orbits.verify(dict(row, **stretched))

    def test_bidirectional_hohmann(self):
        rows = _rows("hohmann")
        for row in rows:
            reverse = next(r for r in rows if r["mu"] == row["mu"]
                           and r["r1"] == row["r2"] and r["r2"] == row["r1"])
            for key in ("dv_sq_lower", "dv_sq_upper"):
                self.assertEqual(row[key], reverse[key])
        # Transfer speeds are 7/5 and 1/35, circular speeds 1 and 1/7.
        exact = next(r for r in rows if r["r1"] == "1" and r["r2"] == "49")
        self.assertEqual(exact["dv_sq_lower"], "324/1225")
        self.assertEqual(exact["dv_sq_upper"], "324/1225")

    def test_hohmann_encloses_finer_bounds(self):
        # Independent construction via sqrt(n/d) = sqrt(n*d)/d.
        def enclose(square):
            n, d = square.numerator, square.denominator
            k = isqrt(n * d * 10**24)
            exact = k**2 == n * d * 10**24
            return Q(k, d * 10**12), Q(k if exact else k + 1, d * 10**12)

        for row in _rows("hohmann"):
            if Q(row["r1"]) > Q(row["r2"]):
                continue
            c1, t1, c2, t2 = (enclose(Q(row[k])) for k in
                              ("circular1_sq", "transfer1_sq", "circular2_sq", "transfer2_sq"))
            lo = t1[0] - c1[1] + c2[0] - t2[1]
            hi = t1[1] - c1[0] + c2[1] - t2[0]
            self.assertGreater(lo, 0)
            self.assertLessEqual(Q(row["dv_sq_lower"]), lo**2)
            self.assertGreaterEqual(Q(row["dv_sq_upper"]), hi**2)

    def test_triangular_symmetry(self):
        rows = _rows("cr3bp")
        for left, right in zip(rows[::2], rows[1::2], strict=True):
            self.assertEqual((left["point"], right["point"]), ("L4", "L5"))
            for key in ("x", "jacobi", "c0", "discriminant", "stability"):
                self.assertEqual(left[key], right[key])
            for key in ("y_sqrt3", "uxy_sqrt3"):
                self.assertEqual(Q(left[key]), -Q(right[key]))

    def test_strict_routh_bracket(self):
        # The smaller root satisfies (1 - 2*mu)^2 = 23/27.
        by_mass = {Q(row["mu"]): row for row in _rows("cr3bp")}
        below, above = Q(3852, 100000), Q(3853, 100000)
        self.assertGreater((1 - 2 * below)**2, Q(23, 27))
        self.assertLess((1 - 2 * above)**2, Q(23, 27))
        self.assertEqual(by_mass[below]["stability"], "stable")
        self.assertEqual(by_mass[above]["stability"], "unstable")
        for mass in (Q(1, 20), Q(1, 10)):
            self.assertLess(Q(by_mass[mass]["discriminant"]), 0)
            with self.assertRaisesRegex(ValueError, "stability"):
                orbits.verify(dict(by_mass[mass], stability="stable"))

    def test_unbalanced_equilibrium(self):
        row = _rows("cr3bp")[0]
        with self.assertRaisesRegex(ValueError, "distance"):
            orbits.verify(dict(row, y_sqrt3="1/3"))
        with self.assertRaisesRegex(ValueError, "Jacobi"):
            orbits.verify(dict(row, jacobi="3"))


if __name__ == "__main__":
    unittest.main()
