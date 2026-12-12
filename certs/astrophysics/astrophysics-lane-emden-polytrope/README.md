# Exact Lane–Emden polytropes

This repository verifies regular Newtonian polytropes with rational arithmetic.
It checks closed solutions, formal series, stellar binding energy and the
Chandrasekhar stability boundary. The [derivations](PROOFS.md) give the
continuum arguments behind the algebraic checks.

## Reproduce the checks

Use Python 3.10 or later, Make, `sha256sum` and a C11 compiler with target
attributes, AddressSanitizer and UndefinedBehaviorSanitizer on Linux.
The Python programs use only the standard library.

```sh
make check
make bench
```

`make check` sets `OMP_NUM_THREADS=1`. It checks the hashes, regenerates the
data in memory and verifies the certificates under `-I -B`, `-I -O -B` and
`-I -B -W error`. It builds and tests both optimized and sanitized C binaries.
Verification leaves the tracked files untouched. `make regenerate` rewrites
the eight JSONL files and [SHA256SUMS](SHA256SUMS).

## Exact results

The Lane–Emden equation is $(\xi^2\theta')'+\xi^2\theta^n=0$ with
$\theta(0)=1$ and $\theta'(0)=0$.

| Index | Regular solution | Surface and mass |
| --- | --- | --- |
| 0 | $1-\xi^2/6$ | $\xi_1^2=6$, $\xi_1\theta'(\xi_1)=-2$, $\rho_c/\bar\rho=1$ |
| 1 | $\sin(\xi)/\xi$ | $314159/100000<\xi_1=\pi<314160/100000$ |
| 5 | $(1+\xi^2/3)^{-1/2}$ | Infinite radius, $-\xi^2\theta'\to\sqrt{3}$ |

For $n=0,1,3/2,2,3,4,5$ the formal ODE residual vanishes through degree 16.
The linear case extends to degree 30. One extra coefficient in each row
supplies the last second derivative. Alternating bounds isolate the first
zero for $n=1$. Two adjacent binary32 inputs straddle this zero. The
[specified summation order](PROOFS.md#cancellation-near-the-first-root)
reverses the sign at **both** inputs, even though the exact degree-32
polynomial already has the correct sign.

For $0<n<5$, set $P=K\rho^\gamma$ with $\gamma=1+1/n$ and zero surface
pressure. The virial theorem and Betti–Ritter identity give

$$
\Omega=-\frac{3}{5-n}\frac{GM^2}{R},\qquad
E=-\frac{3-n}{5-n}\frac{GM^2}{R},\qquad
E''(1)=(3\gamma-4)|\Omega|.
$$

Here $E''(1)$ measures a fixed-mass displacement $r\mapsto\lambda r$.
The radial mode test assumes a constant adiabatic exponent equal to
$\gamma$.

| Index | Total energy | Curvature | Linear radial behavior |
| --- | --- | --- | --- |
| $0<n<3$ | Negative | Positive | Stable |
| $n=3$ | Zero | Zero | Neutral homologous mode |
| $3<n<5$ | Positive | Negative | A growing mode exists |

For $3<n<5$ the energy decreases without bound along contraction. Linear
instability alone cannot predict the outcome of every perturbation.
At $n=0$ incompressibility forbids a radial compression. The binding
energy has a finite limit and the curvature has no finite value.

At fixed $K$ and index, $M^{n-1}R^{3-n}$ is constant. At $n=1$ the
radius is fixed. At $n=3/2$ the radius scales as $M^{-1/3}$. At $n=3$
the mass is independent of the radius. This gives the ideal Chandrasekhar mass for an
ultrarelativistic electron gas at fixed composition.

The central pressure satisfies $P_c\ge GM^2/(8\pi R^4)$. Non-increasing
density strengthens the lower bound by a factor of three, with equality
for the uniform sphere. These bounds assume Newtonian gravity.

The Pohozaev identity excludes a finite surface for $n\ge5$. At the
pole $n=5$, the Plummer scale length $a$ gives
$\Omega=-3\pi GM^2/(32a)$. For $n>5$ the mass and the magnitude of the
gravitational energy both diverge.

## Verification design

[generate.py](generate.py) constructs the series from the differentiated
power law and rounds the cancellation examples using binary32 packing.
[verify.py](verify.py) imports no producer code. It expands binomial powers
by Cauchy products and implements binary32 rounding with exact rational
ties to even. Sparse polynomial identities check the ODEs, mass
monotonicity, energy relations, pressure examples and radial variation.

The [215 records](data/) store rationals as reduced strings. The compact
table uses integer signs and `null` for quantities undefined at $n=0$.
Energies use $GM^2/R$ as the unit. The pressure table uses $GM^2/(8\pi R^4)$.
The verifier mutates every scalar field and coefficient, then checks
schema, ordering and integrity failures separately.

The independent [C11 engine](native/README.md) generates 65,536 bounded
integer rows. It compares eight 64-bit outputs per row with a reference
calculation, checks every shorter batch length and injects 1,792 faults.
Runtime CPU detection selects scalar, AVX2 or AVX-512F and tests every
available implementation. `make bench` reports median time per row and
speedup over scalar for a cache-resident batch on one thread.

## License

[Apache-2.0](LICENSE)
