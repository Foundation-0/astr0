"""Independent integer replay of the paired, controlled detection experiment."""

import struct

PERMUTATIONS = 10_000
METHODS = ("BLS", "box_median", "box_Huber", "LS", "rv_median", "rv_Huber")
RATES = (0, 10, 25)
SERIES = [(rate, r, signal) for rate in RATES for r in range(32) for signal in (0, 1)]
N = 160
COS = (5, 3, 0, -4, -5, -3, 0, 4)
SIN = (0, 4, 5, 3, 0, -4, -5, -3)
COS2 = (1, 0, -1, 0, 1, 0, -1, 0)
SIN2 = (0, 1, 0, -1, 0, 1, 0, -1)


class Stream:
    """xorshift32, rejecting the incomplete tail among 2**32 - 1 states."""

    def __init__(self, seed):
        self.state = seed

    def draw(self, n):
        mask = 2**32 - 1
        while True:
            x = self.state
            x ^= (x << 13) & mask
            x ^= x >> 17
            x ^= (x << 5) & mask
            self.state = x
            if x - 1 < mask - mask % n:
                return (x - 1) % n

    def shuffle(self):
        p = list(range(N))
        for i in range(N - 1, 0, -1):
            j = self.draw(i + 1)
            p[i], p[j] = p[j], p[i]
        return p


def series(rate, r, signal):
    rng = Stream(987654321 + 100003 * r)
    flux, rv, signs = zip(*[tuple(2 * rng.draw(2) - 1 for _ in range(3)) for _ in range(N)])
    fmask, rmask = rng.shuffle(), rng.shuffle()
    box = (0, 4) if r % 2 else (0,)
    wave = [-10 * y for y in SIN2] if r % 2 else [-2 * y for y in SIN]
    count = N * rate // 100
    return (
        [100 if fmask[i] < count else y - signal * 10 * (i // 20 in box)
         for i, y in enumerate(flux)],
        [100 * signs[i] if rmask[i] < count else y + signal * wave[i // 20]
         for i, y in enumerate(rv)],
    )


# One Python integer holds 192 independent sums in unsigned 16-bit lanes.
# Offsets for negative inputs cancel in all subsequent zero-sum contrasts.
WIDTH = 16 * len(SERIES)
MASK = (1 << WIDTH) - 1
ONES = MASK // 65535
HALF = 32768
UNPACK = struct.Struct("<" + "H" * len(SERIES))


def lanes(xs):
    return int.from_bytes(UNPACK.pack(*xs), "little")


def unpack(contrast):
    return UNPACK.unpack((HALF * ONES + contrast).to_bytes(UNPACK.size, "little"))


def huber(row):
    center = sum(sorted(row)[79:81])
    residual = [2 * y - center for y in row]
    clip = max(20, sorted(map(abs, residual))[119])
    return [max(-clip, min(clip, z)) for z in residual]


class Folds:
    """Pack each cadence with raw, Huber and order-statistic fields."""

    def __init__(self, rows):
        levels = sorted(set().union(*rows))
        self.gaps = [b - a for a, b in zip(levels, levels[1:])]
        self.data = []
        for column, psi in zip(zip(*rows), zip(*map(huber, rows))):
            fields = [lanes(y + 100 for y in column), lanes(z + 44 for z in psi)]
            fields.extend(lanes(y > a for y in column) for a in levels[:-1])
            self.data.append(sum(field << (WIDTH * i) for i, field in enumerate(fields)))
        ones = sum(ONES << (WIDTH * i) for i in range(len(self.gaps)))
        self.plus5, self.plus6, self.flag = 5 * ones, 6 * ones, 16 * ones

    def fold(self, order):
        sums, medians, huber = [], [], []
        for j in range(0, N, 20):
            block = sum(map(self.data.__getitem__, order[j:j + 20]))
            sums.append(block & MASK)
            huber.append((block >> WIDTH) & MASK)
            counts = block >> (2 * WIDTH)
            # With k of 20 above a threshold the upper middle exceeds it
            # iff k>=10, the lower iff k>=11. Test both in bulk.
            above = (((counts + self.plus5) & self.flag) +
                     ((counts + self.plus6) & self.flag)) >> 4
            med = 0
            for gap in self.gaps:
                med += (above & MASK) * gap
                above >>= WIDTH
            medians.append(med)
        return sums, medians, huber


def scores(flux, rv, order):
    for bins in flux.fold(order):
        total = sum(bins)
        long = unpack(total - 8 * bins[0])
        short = unpack(total - 4 * (bins[0] + bins[4]))
        yield [(3 * (a - HALF)**2 if a > HALF else 0, 7 * (b - HALF)**2 if b > HALF else 0)
               for a, b in zip(long, short)]
    for bins in rv.fold(order):
        dots = [unpack(sum(x * y for x, y in zip(bins, weights)))
                for weights in (COS, SIN, COS2, SIN2)]
        yield [((a - HALF)**2 + (b - HALF)**2, 25 * ((c - HALF)**2 + (d - HALF)**2))
               for a, b, c, d in zip(*dots)]


def calibrate(permutations):
    flux, rv = map(Folds, zip(*(series(*key) for key in SERIES)))
    observed = list(scores(flux, rv, list(range(N))))
    limits = [[max(pair) for pair in method] for method in observed]
    counts = [[0] * len(SERIES) for _ in METHODS]
    checksums = [[0] * len(SERIES) for _ in METHODS]
    rng = Stream(123456789)
    for _ in range(permutations):
        for method, cut, hits, sums in zip(scores(flux, rv, rng.shuffle()), limits, counts, checksums):
            for i, (a, b) in enumerate(method):
                top = a if a > b else b
                hits[i] += top >= cut[i]
                sums[i] += top
    return observed, counts, checksums


def holm(counts, permutations):
    reject = set()
    for rate in RATES:
        family = [(counts[m][i], m, i) for i, key in enumerate(SERIES) if key[0] == rate
                  for m in range(len(METHODS))]
        for rank, (exceed, m, i) in enumerate(sorted(family)):
            if (1 + exceed) * 20 * (len(family) - rank) > 1 + permutations:
                break
            reject.add((m, i))
    return reject


def check_design():
    # Balanced noise cancels within a cell. Depth ten gives a raw step of
    # 200, median step 20 and Huber step 400. Clipping rounds the RV peaks
    # from 400 to 380 in magnitude, leaving the other projections intact.
    flux, rv = [], []
    for _, r, _ in SERIES:
        box = (0, 4) if r % 2 else (0,)
        wave = [-10 * y for y in SIN2] if r % 2 else [-2 * y for y in SIN]
        flux.append([z - 10 * (j in box) for j in range(8) for z in [-1, 1] * 10])
        rv.append([z + wave[j] for j in range(8) for z in [-1, 1] * 10])
    table = list(scores(Folds(flux), Folds(rv), list(range(N))))
    for i, (_, r, _) in enumerate(SERIES):
        a, b = (6, 6) if r % 2 else (7, 3)
        for m, d in enumerate((200, 20, 400)):
            if table[m][i] != (3 * (a * d)**2, 7 * (b * d)**2):
                raise RuntimeError("box contrast failed")
        for m, peak in enumerate((4000, 400, 7600 if r % 2 else 7800), 3):
            if table[m][i] != ((0, peak**2) if r % 2 else (peak**2, 0)):
                raise RuntimeError("sinusoid projection failed")

    # Forty replacements cannot inflate the clip beyond 44. A forty-first
    # replacement can set it to an arbitrary size even for a flat baseline.
    for magnitude in (100, 10**20):
        if huber([0] * 120 + [magnitude] * 40)[-1] != 20:
            raise RuntimeError("bounded Huber score failed")
        if huber([0] * 119 + [magnitude] * 41)[-1] != 2 * magnitude:
            raise RuntimeError("upper trim boundary failed")

    # At p=2/10001, Holm can continue with 250 remaining but stops at 251.
    for zeros, expected in ((133, 133), (134, 384)):
        hits = [[int(6 * i + m >= zeros) for i in range(len(SERIES))] for m in range(6)]
        if len(holm(hits, 10000)) != expected:
            raise RuntimeError("Holm step-down boundary failed")


def run(permutations):
    observed, counts, checksums = calibrate(permutations)
    decisions = holm(counts, permutations)
    summary = {(rate, method): [0, 0, 0] for rate in RATES for method in METHODS}
    for i, (rate, r, signal) in enumerate(SERIES):
        for m, method in enumerate(METHODS):
            pair = observed[m][i]
            decision = (m, i) in decisions
            print("series", rate, r, signal, method, *pair, counts[m][i], checksums[m][i], int(decision))
            if decision:
                correct = pair[r % 2] > pair[1 - r % 2]
                summary[rate, method][(0 if correct else 1) if signal else 2] += 1
    for key, values in summary.items():
        print("summary", *key, *values)


if __name__ == "__main__":
    check_design()
    run(PERMUTATIONS)
