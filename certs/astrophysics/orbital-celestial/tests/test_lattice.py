"""Compare full states at every step, including unaligned vector tails."""

import ctypes as c
from fractions import Fraction
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import lattice
import native


class LatticeTests(unittest.TestCase):
    def test_all_steps(self):
        n, steps = 37, 4096
        array = c.c_int32 * n
        for model in lattice.MODELS:
            q, p = lattice.initial(n)
            total = sum(p)
            self.assertNotEqual(total, 0)
            states = {isa: (array(*q), array(*p)) for isa in native.paths()}
            for step in range(1, steps + 1):
                q, p = lattice.advance(model, q, p, 1)
                if model == "pairs":
                    self.assertEqual(sum(p), total)
                for isa, (x, y) in states.items():
                    status = native.library().lattice_run(native.ISA.index(isa),
                        native.MODELS.index(model), x, y, n, 1, 1)
                    self.assertEqual(status, 0)
                    if list(x) != q or list(y) != p:
                        self.fail(f"{model} {isa} differs at step {step}")
                    if model == "pairs":
                        self.assertEqual(sum(y), total)
            for isa in native.paths():
                self.assertEqual(native.advance(isa, model, q, p, steps, -1), lattice.initial(n))

    def test_harmonic_reflection_symmetry(self):
        # Odd onsite forces preserve a mirrored zero-momentum configuration.
        q, p = lattice.initial(19)
        q += [-x for x in q]
        p += [-x for x in p]
        expected = lattice.advance("harmonic", q, p, 4096)
        self.assertEqual(sum(expected[1]), 0)
        for isa in native.paths():
            self.assertEqual(native.advance(isa, "harmonic", q, p, 4096), expected)

    def test_signed_remainders_and_reversal(self):
        for x in range(-97, 98):
            for scale in (16, 32):
                self.assertEqual(lattice.truncate(x, scale), int(Fraction(x, scale)))
        for n in range(1, 39):
            q = [((i * 31 + n) % 191) - 95 for i in range(n)]
            p = [((i * 17 - n) % 193) - 96 for i in range(n)]
            for model in lattice.MODELS:
                expected = lattice.advance(model, q, p, 23, -1)
                self.assertEqual(lattice.advance(model, *expected, 23), (q, p))
                for isa in native.paths():
                    self.assertEqual(native.advance(isa, model, q, p, 23, -1), expected)
                    self.assertEqual(native.advance(isa, model, *expected, 23), (q, p))

    def test_one_sided_force_obstruction(self):
        # A single missed opposite contribution on the edge 0 -> 64.
        q = [0, 64, 17]
        correct = lattice.impulses("pairs", q)
        self.assertEqual(correct, [2, -3, 1])
        self.assertEqual(sum(correct), 0)
        broken = correct.copy()
        broken[1] += lattice.truncate(q[1] - q[0], 32)
        self.assertEqual(sum(broken), 2)

    def test_reject_unsafe_intermediate_states(self):
        limit = lattice.LIMIT
        for x, y in ((-limit, limit), (limit, limit), (-limit, limit - limit // 32)):
            q, p = [0]*35, [0]*35
            q[16], p[16] = x, y
            with self.assertRaises(OverflowError):
                lattice.advance("harmonic", q, p, 1)
            for isa in native.paths():
                with self.assertRaises(OverflowError):
                    native.advance(isa, "harmonic", q, p, 1)
                self.assertEqual(native.advance(isa, "harmonic", q, p, 0), (q, p))

    def test_invalid_arguments(self):
        for args in (([], [], 1), ([0], [0], -1), ([1], [1], True),
                     ([0], [1, 2], 1), ([2**32], [0], 0), ([True], [0], 1)):
            with self.assertRaises(ValueError):
                native.advance("auto", "pairs", *args)
            with self.assertRaises(ValueError):
                lattice.advance("pairs", *args)
        for path in set(native.ISA) - set(native.paths()):
            with self.assertRaises(ValueError):
                native.advance(path, "harmonic", [1], [2], 1)


if __name__ == "__main__":
    unittest.main()
