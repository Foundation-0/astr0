"""Exact period sets for an anchored, linear ephemeris. All times are in days."""

from collections import defaultdict
from fractions import Fraction as Q
from math import ceil, floor


def exact(value):
    if not isinstance(value, (int, Q)):
        raise TypeError("use integers or fractions")
    return Q(value)


def interval(pair):
    lo, hi = map(exact, pair)
    if lo > hi:
        raise ValueError("reversed interval")
    return lo, hi


def period_bands(domain, dates, bright, half):
    """Maximal closed bands. The known centre at day zero fixes the origin.

    Each date interval must contain a centre. Each closed bright interval
    must avoid every open dip of half-duration 'half', including the anchor.
    """
    low, high = interval(domain)
    half = exact(half)
    if low <= 0 or half <= 0:
        raise ValueError("period and half-duration must be positive")
    required = [interval(pair) for pair in dates]
    required = [(a, b) for a, b in required if not a <= 0 <= b]
    veto = [(a - half, b + half) for a, b in map(interval, bright)]
    if any(a < 0 < b for a, b in veto):
        return []

    # Reserve slot 0 for the domain. All forbidden intervals share one slot.
    blocked = len(required) + 1
    changes = defaultdict(list)

    def add(slot, left, right):
        # The second key delays the update until after testing the cut.
        is_open = slot == blocked
        changes[left, is_open].append((slot, 1))
        changes[right, not is_open].append((slot, -1))

    add(0, low, high)
    for i, (a, b) in enumerate(required + veto, 1):
        for u, v in ((a, b), (-b, -a)):
            for k in range(max(1, ceil(u / high)), floor(v / low) + 1):
                add(min(i, blocked), u / k, v / k)

    counts = [0] * (blocked + 1)
    missing = blocked
    bands = []
    start = None
    for (p, _), updates in sorted(changes.items()):
        for slot, delta in updates:
            if slot != blocked and counts[slot] == 0:
                missing -= 1
            counts[slot] += delta
            if slot != blocked and counts[slot] == 0:
                missing += 1
        allowed = missing == 0 and counts[blocked] == 0
        if allowed and start is None:
            start = p
        elif not allowed and start is not None:
            bands.append((start, p))
            start = None
    return bands


def check(condition, detail):
    if not condition:
        raise ArithmeticError(detail)


def verified(domain, dates, bright, half):
    """Independently check every cut and open cell by counting integer cycles."""
    bands = period_bands(domain, dates, bright, half)
    low, high = map(Q, domain)
    check(all(low <= a <= b <= high for a, b in bands), bands)
    check(all(a[1] < b[0] for a, b in zip(bands, bands[1:])), bands)

    cuts = {low, high}
    expanded = [(a - half, b + half) for a, b in bright]
    for a, b in list(dates) + expanded:
        for edge in (a, b):
            for k in range(1, floor(abs(edge) / low) + 1):
                p = abs(Q(edge)) / k
                if low <= p <= high:
                    cuts.add(p)
    for a, b in bands:
        cuts.update((a, b))
    ends = sorted(cuts)
    for p in ends + [(a + b) / 2 for a, b in zip(ends, ends[1:])]:
        detected = all(ceil(a / p) <= floor(b / p) for a, b in dates)
        clear = all(floor(a / p) + 1 >= b / p for a, b in expanded)
        check((detected and clear) == any(a <= p <= b for a, b in bands), p)
    return bands


P = Q(2556, 7)
GAP = 4 * P
DOMAIN = (110, 400)
DATES = ((0, 0), (GAP - Q(1, 10000), GAP + Q(1, 10000)))
BRIGHT = ((201, 228), (279, 306), (384, 411), (473, 500))
EXTRA = ((169, 196),)
HALF = Q(1, 10)


def branch(n):
    return tuple(t / n for t in DATES[1])


def show(band):
    return f"[{band[0]},{band[1]}]"


def grid_misses(bands, steps):
    low, high = DOMAIN
    scale = Q(steps, high - low)
    # Integer index bounds, followed by a separate enumeration of all nodes.
    gaps = []
    for a, b in bands:
        first = ceil((a - low) * scale)
        last = floor((b - low) * scale)
        check(first > last, (steps, first, last))
        gaps.append(f"{last}..{first}")
    scaled = [(ceil(a * steps), floor(b * steps)) for a, b in bands]
    hits = sum(any(a <= value <= b for a, b in scaled)
               for value in range(low * steps, high * steps + 1, high - low))
    check(hits == 0, (steps, hits))
    print(f"grid steps={steps} hits={hits}/{steps + 1} bracketing indices", *gaps)


def fold_witness():
    n = 10000
    t = n * P - HALF + Q(1, 10**11)
    p = float(P)
    cycle = round(float(t) / p)
    folded = abs(float(t) - cycle * p)
    check(cycle == n and abs(t - n * P) < HALF and folded > float(HALF), folded)
    print(f"fold n={n} inside={abs(t - n * P)} half={HALF} outside64={folded!r}")


def main():
    # Endpoint contact, coincident open vetoes, signed epochs, overlapping
    # predictions and a bright interval crossing the anchor.
    check(verified((6, 10), (), ((7, 7), (9, 9)), 1) == [(6, 6), (8, 8), (10, 10)],
          "isolated periods")
    check(verified((3, 5), ((-10, -8), (4, 12)), ((-7, -6),), 1) == [(4, 5)],
          "signed cycles")
    check(verified((1, 2), (), ((-1, 1),), 1) == [], "anchor veto")
    check(verified((6, 6), ((6, 6),), ((1, 5),), 1) == [(6, 6)], "contact")
    check(verified((10, 18), ((9, 16),), ((24, 26),), 1)
          == [(10, Q(23, 2)), (Q(27, 2), 16)], "split band")

    raw = verified(DOMAIN, DATES, (), HALF)
    check(raw == [branch(n) for n in range(13, 3, -1)], raw)
    bands = verified(DOMAIN, DATES, BRIGHT, HALF)
    check(bands == [branch(8), branch(4)], bands)
    final = verified(DOMAIN, DATES, BRIGHT + EXTRA, HALF)
    check(final == [branch(4)], final)

    # For every rejection, one and the same intervening cycle lies within
    # a bright sector for the entire candidate period band.
    witnesses = []
    for n in range(5, 14):
        a, b = branch(n)
        sectors = BRIGHT + EXTRA if n == 8 else BRIGHT
        vetoes = [(k, left) for left, right in sectors for k in range(1, n)
                  if left < k * a and k * b < right]
        check(vetoes, n)
        k, left = vetoes[0]
        witnesses.append(f"{n}/{k}@{left}")
    print("veto n/cycle@sector-start (including extra)", *witnesses)
    for n, (a, b) in zip((8, 4), bands):
        lo, hi = (n + 1) * a, (n + 1) * b
        check(lo > DATES[1][1], n)
        print(f"n={n} P={show((a, b))} next={show((lo, hi))} "
              f"contacts={show((lo - HALF, hi + HALF))}")
    print("with extra bright sector P=" + show(final[0]))
    for steps in (10000, 50000, 100000):
        grid_misses(bands, steps)
    fold_witness()


if __name__ == "__main__":
    main()
