"""Exact conditions, independent spot checks and obstruction witnesses."""

import sys
import unittest
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import symplectic as sym


class SplittingTests(unittest.TestCase):
    def test_witnesses(self):
        rows = list(sym.records())
        self.assertEqual(len(rows), 22)
        for row in rows:
            self.assertTrue(sym.verify(row))

    def test_harmonic_velocity_and_position_verlet(self):
        self.assertEqual(sym.jacobian("velocity-verlet", "harmonic"),
                         ((Q(7, 8), Q(1, 2)), (Q(-15, 32), Q(7, 8))))
        self.assertEqual(sym.jacobian("position-verlet", "harmonic"),
                         ((Q(7, 8), Q(15, 32)), (Q(-1, 2), Q(7, 8))))

    def test_nonlinear_kicks_use_current_position(self):
        # f'(q) goes from 0 to -108 during this step.
        self.assertEqual(sym.jacobian("velocity-verlet", "polynomial"),
                         ((1, 1), (-54, -53)))
        # At the corrected middle kick, f + f'f/24 = -9q² + 27q³/4.
        # The derivative at q=3 is 513/4, giving J_qq = 1 + 513/12.
        self.assertEqual(sym.jacobian("force-gradient", "polynomial")[0][0], Q(175, 4))

    def test_kepler_radial_and_transverse_modes(self):
        j = sym.jacobian("velocity-verlet", "kepler")
        # Radial stretch 2/r³, transverse compression -1/r³. Initial p = 0.
        for q, slope in [((1, 2, 2), Q(2, 27)), ((0, 1, -1), Q(-1, 27))]:
            new_q = tuple(sum(x*y for x, y in zip(row[:3], q)) for row in j[:3])
            self.assertEqual(new_q, tuple((1 + slope/8)*x for x in q))

    def test_exact_order(self):
        for name, (order, stages) in sym._METHODS.items():
            with self.subTest(name=name):
                sym.check_order(stages, order)
                with self.assertRaises(ValueError):
                    sym.check_order(stages, order+1)

    def test_omitting_force_gradient_breaks_order(self):
        stages = sym._METHODS["force-gradient"][1]
        stripped = tuple(("K" if op == "G" else op, h) for op, h in stages)
        sym.check_order(stripped, 2)
        with self.assertRaises(ValueError):
            sym.check_order(stripped, 4)

    def test_cubic_basis(self):
        root = sym._Cubic(Q(0), Q(1), Q(0))
        self.assertEqual(root * root * root, 2)
        self.assertEqual((2 + (-root)) * sym._OUTER, 1)

    def test_unit_volume_can_lose_symplecticity(self):
        matrix = ((2, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, Q(1, 2)))
        self.assertEqual(sym._determinant(matrix), 1)
        with self.assertRaises(ValueError):
            sym.check_symplectic(matrix)
        with self.assertRaises(ValueError):
            sym.check_symplectic(((True, 0), (0, 1)))

    def test_changed_component_is_rejected(self):
        row = next(r for r in sym.records() if r.get("method") == "forest-ruth-yoshida")
        row["jacobian"][0][1][2] = "77"
        with self.assertRaises(ValueError):
            sym.verify(row)

    def test_euler_growth_and_verlet_oscillation(self):
        for n in range(1, 13):
            row = sym.drift(1, 1, n)
            self.assertTrue(sym.verify(row))
            self.assertEqual(row["euler_energy_ratio"], str(2**n))
            self.assertEqual(row["verlet_energy_ratio"], "13/16" if n % 3 else "1")
        with self.assertRaises(ValueError):
            sym.check_symplectic(((1, 1), (-1, 1)))

    def test_shadow_bound_domain(self):
        for args in [(1, 2, 1), (1, 3, 1), (0, 1, 1), (1, 0, 1), (1, 1, 0), (True, 1, 1)]:
            with self.assertRaises(ValueError):
                sym.drift(*args)


if __name__ == "__main__":
    unittest.main()
