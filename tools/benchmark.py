"""Single-threaded, wall-clock comparison of the two lattice maps.

One site-step advances one position and momentum through both half kicks
and the intervening drift. Rates count millions of site-steps per second.
Each speedup is baseline median time divided by the row's median time.

Time the Python oracle on three independent trajectories. For each native
path, time five batches of 32 independent copies of the same trajectory.
Build input buffers and typed arguments before timing. Native times include
the call overhead, dispatch and range checks. Python times include the
oracle's validation and internal allocations. Compare all final states
outside the timed regions. Keep variable measurements in build/benchmark.txt
so the verification summary is deterministic.
"""

import ctypes as c
import os
from pathlib import Path
from statistics import median
import sys
from time import perf_counter_ns

os.environ["OMP_NUM_THREADS"] = "1"
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import lattice
import native

SITES = 4096
STEPS = 128
BATCH = 32
VECTOR = c.c_int32 * SITES
REPORT = native.LIBRARY.with_name("benchmark.txt")


def time_oracle(model, q, p):
    times = []
    expected = None
    for _ in range(3):
        start = perf_counter_ns()
        result = lattice.advance(model, q, p, STEPS)
        times.append(perf_counter_ns() - start)
        if expected is not None and result != expected:
            raise ValueError(f"{model} oracle changed between trials")
        expected = result
    if model == "pairs" and sum(expected[1]) != sum(p):
        raise ValueError("pair momentum changed")
    return median(times), tuple(bytes(VECTOR(*v)) for v in expected)


def time_native(path, model, q, p, expected):
    run = native.library().lattice_run
    isa = c.c_int(native.ISA.index(path))
    law = c.c_int(native.MODELS.index(model))
    n, steps, direction = c.c_size_t(SITES), c.c_size_t(STEPS), c.c_int(1)
    x0, y0 = VECTOR(*q), VECTOR(*p)
    times = []
    for _ in range(5):
        states = [(VECTOR.from_buffer_copy(x0), VECTOR.from_buffer_copy(y0))
                  for _ in range(BATCH)]
        start = perf_counter_ns()
        for x, y in states:
            status = run(isa, law, x, y, n, steps, direction)
            if status:
                raise ValueError(f"{model} {path} failed with status {status}")
        times.append(perf_counter_ns() - start)
        for x, y in states:
            if (bytes(x), bytes(y)) != expected:
                raise ValueError(f"{model} {path} disagrees with Python")
    return median(times) / BATCH


def main():
    q, p = lattice.initial(SITES)
    print(f"{SITES} sites × {STEPS} steps per trajectory")
    lines = ["model      path         ms/run   M site-steps/s    vs scalar   vs Python"]
    for model in lattice.MODELS:
        oracle_ns, expected = time_oracle(model, q, p)
        times = {"python": oracle_ns}
        for path in native.paths():
            times[path] = time_native(path, model, q, p, expected)
        for path, ns in times.items():
            rate = 1000 * SITES * STEPS / ns
            lines.append(f"{model:<10} {path:<9} {ns / 1e6:9.3f} {rate:16.2f}"
                         f" {times['scalar'] / ns:11.4f}x {oracle_ns / ns:10.2f}x")
    REPORT.write_text("\n".join(lines) + "\n", encoding="ascii")
    print("All trajectories verified. Timings saved in build/benchmark.txt")


if __name__ == "__main__":
    main()
