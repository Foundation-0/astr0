# Exact certificates for celestial mechanics

Verify **106 exact certificates** for two-body orbits, symplectic steps,
rotating-frame equilibria and integer lattice dynamics. The Python oracle
uses integers, fractions and integer square roots. An independent C11
implementation checks the identities and runs scalar, AVX2 and AVX-512F
propagators. No package downloads or network access are needed.

## Run

Use a Linux environment with Python 3.10 or later, Make, a C11 compiler
with address and undefined-behavior sanitizers, and `sha256sum`. SIMD
dispatch uses x86 target attributes where available. Other builds use
the scalar kernel.

```sh
make check       # payload hashes, sanitizers, all three Python modes
make verify      # replay the saved certificates
make test        # verification, unit tests and adversarial suites
make benchmark   # compare every available path with scalar C and Python
```

The build sets `OMP_NUM_THREADS=1` and `WEIGHTS=0`. Native code compiles
with `-std=c11 -O3 -Wall -Wextra -Werror -pedantic`. The full check runs
the tests and benchmark under each of `python3 -I -B`, `python3 -I -O -B`
and `python3 -I -B -W error`.

| Checked records | Count | Exact result |
| --- | ---: | --- |
| Kepler states | 48 | 24 elliptic, 8 parabolic, 16 hyperbolic |
| Third-law pairs | 4 | Equal normalized period ratios |
| Hohmann transfers | 8 | Four radius pairs in both directions |
| Splitting Jacobians | 18 | Six methods on three systems, all symplectic with determinant 1 |
| Energy and area | 4 | Euler expansion, constant Verlet shadow energy |
| Triangular equilibria | 16 | Eight linearly stable, eight unstable |
| Lattice trajectories | 8 | Zero differing bits on every tested path |

The test suite includes **37 unit tests**, **172/172 killed source
mutations** and **1,586/1,586 rejected corruptions**. Of the corruptions,
1,480 are well-formed forgeries checked independently by both backends.
The other 106 contain duplicate keys. See [verification details](docs/verification.md)
for the schema, native arithmetic bounds and exact modular matrix proof.

## Kepler orbits and the Laplace–Runge–Lenz vector

The [fixtures](data/certificates.jsonl) sample 12 orbits at four rational
true anomalies each. Half the states lie in an inclined plane. The
certificates require a positive rational radius $R$ and nonzero angular
momentum. For each state they check the LRL vector $A$ alongside the
specific angular momentum and energy.

$$
h=r\times v,\quad E=\tfrac12 v\cdot v-\mu/R,\quad
A=v\times h-\mu r/R,\quad A\cdot h=0,\quad
A\cdot A=\mu^2+2E(h\cdot h)=\mu^2 e^2.
$$

For ellipses they also check $a=-\mu/(2E)$ by vis-viva. The state
$r=(2/3,0,0)$, $v=(0,3/2,0)$ with $\mu=1$ has $E=-3/8$, $a=4/3$ and
$A=(1/2,0,0)$. The tests reject both a doubled vector and one with its
sign reversed. The sign reversal preserves the norm and orthogonality.

Period records store $T^2/(4\pi^2)=a^3/\mu$. The common factor cancels
in $T_1^2a_2^3=T_2^2a_1^3$. For coplanar circular Hohmann transfers the
budget is the square of the **sum of the two absolute speed changes**.
Each irrational speed lies in a rational interval of width $2^{-20}$.
Exact square roots collapse the interval. With $\mu=1$ and radii 1 and
49, the total impulse is $18/35$ and both squared bounds equal $324/1225$.

The [orbital API](src/orbits.py) also accepts custom integer or fractional
inputs. From the repository root, try

```sh
python3 -I -B - <<'PY'
import sys
from fractions import Fraction as Q
sys.path.insert(0, "src")
import orbits

print(orbits.conic(1, (Q(2, 3), 0, 0), (0, Q(3, 2), 0)))
print(orbits.triangular(Q(1, 20), "L5"))
PY
```

## Störmer–Verlet, fourth-order steps and secular drift

Each Jacobian satisfies $J^T\Omega J=\Omega$ and $\det J=1$.
The systems are a harmonic oscillator, a quadratic force with a moving
derivative, and the Kepler tidal field frozen at $(1,2,2)$. The order
test checks every noncommuting word through the claimed order.

Two Verlet substeps cannot cancel the cubic error while advancing a
full step. The [Forest–Ruth–Yoshida triple jump](https://math.berkeley.edu/~linlin/qasc/live_notes_0315.pdf#page=239)
requires $\sqrt[3]{2}$, represented exactly by rational triples.
Two fully rational fourth-order options use nine Verlet substeps or
two drifts with a force-gradient kick. The [derivation](docs/symplectic.md)
also covers position Verlet, velocity Verlet and two half steps.

For $\omega=1$, $\Delta t=1/2$ and initial $(q,p)=(1,0)$, explicit
Euler multiplies both area and energy by $5/4$ per step. Its energy
ratio after eight steps is $390625/65536$. Velocity Verlet keeps the
physical ratio within $[15/16,1]$ for this initial state and preserves
the shadow quadratic form exactly. The bound requires $0<\omega\Delta t<2$.

## CR3BP equilibria and the Gascheau–Routh boundary

In the circular restricted three-body problem, use normalized rotating
coordinates. The triangular points $L_4$ and $L_5$ have
$x=1/2-\mu$ and $y=\pm\sqrt{3}/2$. Each record stores the rational
coefficient of $\sqrt{3}$ for the ordinate and mixed derivative. Both
primary distances equal one. Zero velocity and exact force balance make
the solution constant, with Jacobi integral $C=3-\mu(1-\mu)$.

The planar characteristic polynomial is
$\lambda^4+\lambda^2+27\mu(1-\mu)/4$. The
[linear stability criterion](https://people.math.osu.edu/gerlach.1/math5756/5757lecturenotes/3-bodyProblem.pdf#page=24)
uses $D=1-27\mu(1-\mu)$ on $0<\mu\le1/2$.

| Mass fraction | $D$ | Both points |
| --- | ---: | --- |
| 1/1000 (Sun–Jupiter proxy) | 973027/1000000 | Stable |
| 3/247 (Earth–Moon proxy) | 41245/61009 | Stable |
| 1/30 | 13/100 | Stable |
| 3852/100000 | 13963/625000000 | Stable |
| 3853/100000 | −2268557/10000000000 | Unstable |
| 1/20 | −113/400 | Unstable |
| 1/10 | −143/100 | Unstable |
| 1/2 | −23/4 | Unstable |

The change of sign brackets $\mu_R=(1-\sqrt{23/27})/2$ strictly.
These claims concern the circular restricted model at equilibrium.
They give no nonlinear stability guarantee or time-integration error bound.

## Fixed-point kernel

The [C interface](csrc/lattice.h) advances onsite harmonic oscillators
or a periodic ring of unit springs by kick–drift–kick. Signed division
truncates toward zero. Each pair contributes equal and opposite impulses.
On 37 sites, **all 4,096 intermediate steps** match the Python oracle
bit for bit. Total pair momentum stays at 58,220 ticks. Reversing the
steps recovers both initial arrays. An omitted opposite impulse in the
negative control changes momentum by two ticks.

Onsite forces can change total momentum. The spring law is one-dimensional.
Neither kernel integrates inverse-square gravity. The [lattice notes](docs/lattice.md)
explain reversibility, the symplectic extension and the checked range
of $\pm(2^{29}-1)$ ticks.

### Example throughput

One single-threaded run on x86-64 used 4,096 sites and 128 steps per
trajectory. Rates are millions of complete site-steps per second.
The benchmark times three Python trials and five batches of 32 native
trials, compares medians, and verifies every final state outside the
timed region. Buffer packing is excluded. Results vary with the host.

| Law | Path | M site-steps/s | vs scalar C | vs Python |
| --- | --- | ---: | ---: | ---: |
| Harmonic | Scalar | 301.14 | 1.00× | 143.79× |
| Harmonic | AVX2 | 2336.58 | 7.76× | 1115.66× |
| Harmonic | AVX-512F | 3250.22 | 10.79× | 1551.89× |
| Pairs | Scalar | 197.77 | 1.00× | 149.50× |
| Pairs | AVX2 | 1588.54 | 8.03× | 1200.85× |
| Pairs | AVX-512F | 2369.73 | 11.98× | 1791.38× |

## Reproduction and license

`make generate` regenerates the corpus after verifying each row.
`make checksums` checks the tracked payload against [SHA256SUMS](SHA256SUMS).
After intentional changes, stage the payload and use `make manifest`.
The manifest excludes itself. Build products live under `build/` and
`make clean` removes them.

[Apache-2.0](LICENSE)
