"""Narrow bindings for the C certificate verifier and integer propagator."""

import ctypes as c
from functools import cache
from pathlib import Path

LIBRARY = Path(__file__).resolve().parents[1] / "build" / "liborbital.so"
ISA = ("auto", "scalar", "avx2", "avx512f")
MODELS = ("harmonic", "pairs")
FIELDS = {
    "conic": "mu r v radius h energy a A e2 family",
    "third_law": "mu a1 a2 period1_sq period2_sq",
    "hohmann": "mu r1 r2 a circular1_sq transfer1_sq circular2_sq transfer2_sq dv_sq_lower dv_sq_upper",
    "cr3bp": "mu point x y_sqrt3 jacobi uxx uxy_sqrt3 uyy c2 c0 discriminant stability",
    "drift": "omega dt steps euler_det euler_energy_ratio verlet_det shadow_factor verlet_energy_ratio shadow_ratio",
}


@cache
def library():
    lib = c.CDLL(str(LIBRARY))
    array = c.POINTER(c.c_int32)
    strings = c.POINTER(c.c_char_p)
    lib.lattice_run.argtypes = [c.c_int, c.c_int, array, array, c.c_size_t, c.c_size_t, c.c_int]
    lib.lattice_supported.argtypes = [c.c_int]
    lib.check_certificate.argtypes = [c.c_char_p, c.c_size_t, strings]
    lib.check_form.argtypes = [c.c_int, c.c_int, c.c_size_t, strings]
    return lib


def paths():
    return tuple(name for i, name in enumerate(ISA) if library().lattice_supported(i))


def advance(isa, model, q, p, steps, direction=1):
    """Copy before calling. Failed trajectories never escape to the caller."""
    if not q or len(q) != len(p):
        raise ValueError("invalid shape")
    if (type(direction) is not int or direction not in (-1, 1)
            or type(steps) is not int or not 0 <= steps <= c.c_size_t(-1).value):
        raise ValueError("invalid step count or direction")
    for v in (q, p):
        if any(type(x) is not int or not -(2**31) <= x < 2**31 for x in v):
            raise ValueError("expected signed 32-bit integers")
    array = c.c_int32 * len(q)
    x, y = array(*q), array(*p)
    status = library().lattice_run(ISA.index(isa), MODELS.index(model),
                                   x, y, len(q), steps, direction)
    if status == 3:
        raise OverflowError("lattice range exceeded")
    if status:
        raise ValueError(f"lattice rejected call ({status})")
    return list(x), list(y)


def _flatten(item):
    if type(item) is list:
        for x in item:
            yield from _flatten(x)
    elif item is None:
        yield b"-"
    elif type(item) is str and item.isascii() and "\0" not in item:
        yield item.encode("ascii")
    else:
        raise ValueError("expected ASCII fields")


def verify(row):
    """Check analytic identities. The Python layer binds a matrix to a method."""
    kind = row["kind"]
    if kind == "symplectic":
        matrix = row["jacobian"]
        degree = 3 if row["method"] == "forest-ruth-yoshida" else 1
        values = list(_flatten(matrix))
        array = (c.c_char_p * len(values))(*values)
        ok = (row["det"] == "1" and row["form"] == "canonical"
              and library().check_form(len(matrix), degree, len(values), array))
    else:
        keys = FIELDS[kind].split()
        values = list(_flatten([row[k] for k in keys]))
        array = (c.c_char_p * len(values))(*values)
        ok = library().check_certificate(kind.encode("ascii"), len(values), array)
    if not ok:
        raise ValueError(f"native {kind} identity failed")
    return True
