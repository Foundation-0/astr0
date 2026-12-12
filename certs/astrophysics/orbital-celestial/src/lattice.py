"""Integer oracle for two kick–drift–kick maps with unit masses."""

LIMIT = 2**29 - 1
MODELS = ("harmonic", "pairs")


def initial(n):
    """A reproducible asymmetric lattice with both signs and nonzero momentum."""
    q = [((1777 * i * i + 314159 * i + 97) % 200003) - 100001 for i in range(n)]
    p = [((123457 * i + 32749) % 65521) - 31000 for i in range(n)]
    return q, p


def truncate(x, scale):
    """Divide toward zero. Python's floor rule differs for negative inputs."""
    return x // scale if x >= 0 else -((-x) // scale)


def impulses(model, q):
    if model == "harmonic":
        return [-truncate(x, 32) for x in q]
    if model != "pairs":
        raise ValueError("unknown force law")
    # Visit each directed ring edge once and scatter both impulses.
    dp = [0] * len(q)
    for j, x in enumerate(q):
        edge = truncate(x - q[j - 1], 32)
        dp[j - 1] += edge
        dp[j] -= edge
    return dp


def validate(q, p, steps, direction):
    if not q or len(q) != len(p) or type(steps) is not int or steps < 0:
        raise ValueError("invalid shape or step count")
    if type(direction) is not int or direction not in (-1, 1):
        raise ValueError("direction must be +1 or -1")
    for vector in (q, p):
        if any(type(x) is not int or abs(x) > LIMIT for x in vector):
            raise ValueError("expected signed lattice coordinates within range")


def advance(model, q, p, steps, direction=1):
    """Return fresh vectors. Reject paths leaving the domain at *any* shear."""
    validate(q, p, steps, direction)
    if model not in MODELS:
        raise ValueError("unknown force law")
    q, p = list(q), list(p)
    for _ in range(steps):
        for stage in (0, 1):
            dp = impulses(model, q)
            p = [v + direction * f for v, f in zip(p, dp)]
            if max(p) > LIMIT or min(p) < -LIMIT:
                raise OverflowError("kick out of range")
            if stage == 0:
                q = [x + direction * truncate(v, 16) for x, v in zip(q, p)]
                if max(q) > LIMIT or min(q) < -LIMIT:
                    raise OverflowError("drift out of range")
    return q, p


def record(model, n, steps):
    q, p = initial(n)
    end_q, end_p = advance(model, q, p, steps)
    if model == "pairs" and sum(end_p) != sum(p):
        raise ValueError("momentum mismatch")
    return dict(kind="lattice", model=model, n=n, steps=steps,
                q=end_q, p=end_p, momentum=sum(end_p))


def records():
    for model in MODELS:
        for n, steps in ((1, 17), (2, 3), (17, 129), (37, 4096)):
            yield record(model, n, steps)


def verify(row):
    model, n, steps = row["model"], row["n"], row["steps"]
    if (type(n) is not int or not 1 <= n <= 4096 or type(steps) is not int
            or not 1 <= steps <= 65536 or n * steps > 2**20):
        raise ValueError("lattice work limit exceeded")
    validate(row["q"], row["p"], steps, 1)
    if type(row["momentum"]) is not int or record(model, n, steps) != row:
        raise ValueError("incorrect lattice result")
    return True
