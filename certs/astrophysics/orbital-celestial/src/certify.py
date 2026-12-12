"""Generate or verify the canonical fixture corpus."""

import argparse
from collections import Counter
from itertools import zip_longest
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import lattice
import native
import orbits
import symplectic

CORPUS = ROOT / "data" / "certificates.jsonl"
LINE_LIMIT = 32 * 1024


def records():
    yield from orbits.records()
    yield from symplectic.records()
    yield from lattice.records()


def encode(row):
    return (json.dumps(row, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode("ascii")


def decode(line):
    """The wire format has one spelling. This also excludes duplicate keys."""
    if not line or len(line) > LINE_LIMIT:
        raise ValueError("line length outside limits")
    try:
        row = json.loads(line.decode("ascii"))
        if type(row) is not dict or type(row.get("kind")) is not str or encode(row) != line:
            raise ValueError("expected one canonical object")
    except (UnicodeError, RecursionError) as exc:
        raise ValueError("bad encoding or nesting") from exc
    return row


def verify_python(row):
    """Check the shape, physical domain, work limits and all derived values."""
    try:
        kind = row["kind"]
        if kind == "lattice":
            return lattice.verify(row)
        if kind in ("symplectic", "drift"):
            return symplectic.verify(row)
        return orbits.verify(row)
    except (KeyError, TypeError, ArithmeticError) as exc:
        raise ValueError("invalid certificate") from exc


def verify_native(row):
    """Replay a schema-checked record using independent C computations."""
    if row["kind"] != "lattice":
        return native.verify(row)
    start = lattice.initial(row["n"])
    for isa in native.paths():
        q, p = native.advance(isa, row["model"], *start, row["steps"])
        if q != row["q"] or p != row["p"] or sum(p) != row["momentum"]:
            raise ValueError(f"lattice result mismatch on {isa}")
    return True


def verify(row):
    """Recompute mathematical claims, independent of corpus membership."""
    verify_python(row)
    return verify_native(row)


def check(stream):
    counts = Counter()
    lines = iter(lambda: stream.readline(LINE_LIMIT + 1), b"")
    for i, (row, line) in enumerate(zip_longest(records(), lines), 1):
        try:
            if row is None or line is None:
                raise ValueError("unexpected record count")
            obj = decode(line)
            verify(obj)
            if line != encode(row):
                raise ValueError("unexpected fixture or order")
            counts[obj["kind"]] += 1
        except ValueError as exc:
            raise ValueError(f"row {i}: {exc}") from exc
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true", help="write deterministic fixtures")
    parser.add_argument("path", type=Path, nargs="?", default=CORPUS)
    args = parser.parse_args()
    if args.generate:
        blocks = []
        for row in records():
            verify(row)
            blocks.append(encode(row))
        args.path.write_bytes(b"".join(blocks))
        print(f"Wrote {len(blocks)} certificates")
        return
    with args.path.open("rb") as stream:
        counts = check(stream)
    summary = " ".join(f"{k}={n}" for k, n in sorted(counts.items()))
    print(f"Verified {counts.total()} certificates ({summary})")
    print("Lattice paths:", ", ".join(native.paths()))


if __name__ == "__main__":
    main()
