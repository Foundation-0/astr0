"""Schema, coverage, limits and trust boundaries."""

from collections import Counter
from io import BytesIO
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import certify
import native


class CorpusTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.lines = certify.CORPUS.read_bytes().splitlines(keepends=True)
        cls.rows = [certify.decode(line) for line in cls.lines]

    def test_inventory(self):
        counts = Counter(row["kind"] for row in self.rows)
        self.assertEqual(counts, dict(conic=48, cr3bp=16, third_law=4, hohmann=8,
                                      symplectic=18, drift=4, lattice=8))
        self.assertEqual(len(set(self.lines)), len(self.lines))

    def test_reject_coverage_changes(self):
        for lines in ([], self.lines[:1], self.lines[1:2], self.lines[:1] * 2):
            with self.assertRaises(ValueError):
                certify.check(BytesIO(b"".join(lines)))

    def test_wire_format(self):
        for line in (b"", b"[]\n", b'{"kind":"x","kind":"x"}\n', b'{"kind":"x"}',
                     b'{"kind":"x"}\r\n', b'{"kind":"x","n":NaN}\n', b"\xff",
                     b"["*2000 + b"]"*2000, b" "*certify.LINE_LIMIT + b"\n"):
            with self.assertRaises(ValueError):
                certify.decode(line)

    def test_unknown_fields_and_types(self):
        representatives = {r["kind"]: r for r in reversed(self.rows)}
        for row in representatives.values():
            for changed in (dict(row, other="0"), dict(row, kind="invalid"), {}, None):
                with self.assertRaises(ValueError):
                    certify.verify(changed)
        for bad in ("0", True, -3, 10**100):
            with self.assertRaises(ValueError):
                certify.verify(dict(representatives["lattice"], steps=bad))

    def test_matrix_binding(self):
        # A matrix for the wrong method can pass a pure canonical-form check.
        row = next(r for r in self.rows if r.get("method") == "velocity-verlet")
        forged = dict(row, method="position-verlet")
        self.assertTrue(native.verify(forged))
        with self.assertRaises(ValueError):
            certify.verify(forged)

    def test_native_boundaries(self):
        row = self.rows[0]
        for bad in ("1\0x", "1/1", "∞", "0", "9223372036854775808"):
            with self.assertRaises(ValueError):
                native.verify(dict(row, mu=bad))


if __name__ == "__main__":
    unittest.main()
