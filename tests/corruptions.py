"""Forge each numeric component separately, plus malformed envelopes."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import certify


def perturb(value):
    """Emit one canonical increment at every numeric leaf of a field."""
    if type(value) is list:
        for i, item in enumerate(value):
            for changed in perturb(item):
                yield value[:i] + [changed] + value[i + 1:]
    elif type(value) is str and value[0] in "-0123456789":
        yield str(Fraction(value) + 1)


def forgeries(row):
    if row["kind"] == "lattice":
        for field in ("p", "q"):
            vector = row[field].copy()
            vector[-1] ^= 1
            yield dict(row, **{field: vector})
        yield dict(row, momentum=row["momentum"] + 1)
    else:
        for key, value in row.items():
            if row["kind"] == "symplectic" and key != "jacobian":
                continue
            for changed in perturb(value):
                yield dict(row, **{key: changed})
    if row["kind"] == "cr3bp":
        label = "unstable" if row["stability"] == "stable" else "stable"
        yield dict(row, stability=label)


def reject(check, value):
    try:
        check(value)
    except ValueError:
        return
    raise RuntimeError(f"{check.__module__} accepted forgery {value!r}")


def main():
    seen = set()
    counts = Counter()
    with certify.CORPUS.open("rb") as stream:
        for raw in stream:
            row = certify.decode(raw)
            certify.verify(row)
            kind = row["kind"]
            for forged in forgeries(row):
                wire = certify.encode(forged)
                if wire == raw or wire in seen:
                    raise RuntimeError("duplicate or unchanged forgery")
                seen.add(wire)
                obj = certify.decode(wire)
                reject(certify.verify_python, obj)
                # Force C evaluation even after the first verifier rejects.
                reject(certify.verify_native, obj)
                counts[kind] += 1
            # Even a duplicate key with the correct value is forbidden.
            duplicate = b'{"kind":"' + kind.encode("ascii") + b'",' + raw[1:]
            reject(certify.decode, duplicate)
            seen.add(duplicate)
            counts["duplicate_key"] += 1
    if len(seen) != counts.total() or len(seen) < 500:
        raise RuntimeError("insufficient distinct corruptions")
    detail = " ".join(f"{k}={n}" for k, n in sorted(counts.items()))
    print(f"Corruptions rejected {len(seen)}/{len(seen)} ({detail})")


if __name__ == "__main__":
    main()
