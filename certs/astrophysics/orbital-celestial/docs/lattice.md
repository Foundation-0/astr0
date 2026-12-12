# Integer dynamics and the C interface

The vectors `q` and `p` contain position and momentum ticks for unit masses.
One tick may represent any common fixed-point unit, for example $2^{-16}$.
The step is $1/16$ in normalized time. Write $R_s(x)$ for the integer
quotient of $x/s$ truncated toward zero.

Each full step applies a half kick, a drift and another half kick at the
new positions. Reverse the signs of all increments to go backward.

| Shear | Increment at site $i$ |
| --- | --- |
| Onsite harmonic half kick | $-R_{32}(q_i)$ |
| Spring half kick | $R_{32}(q_{i-1}-q_i)+R_{32}(q_{i+1}-q_i)$ |
| Drift | $R_{16}(p_i)$ |

The spring graph is a periodic ring. Its central forces act along a
one-dimensional separation. A one-site ring has zero force, and two sites
share two edges. The Python oracle scatters each edge impulse with opposite
signs. The C code gathers each site's contributions from its neighbors.
The oddness of $R_{32}$ makes these equivalent. Dividing after adding the
two separations could change the momentum.

For the pair law, every kick has zero sum and every drift leaves momenta
unchanged. This proves conservation through arbitrarily many successful
steps. For example, deleting one opposite contribution on the edge from
0 to 64 adds two spurious momentum ticks. Onsite oscillators experience an
external restoring force, so arbitrary initial states have no such invariant.

## Geometric interpretation

A kick fixes the positions it reads, and a drift fixes the momenta it reads.
Each is a translation on the remaining integer coordinates. Each is
invertible, so the complete map on the unbounded lattice preserves counting
measure. Within the checked domain every accepted path can be retraced
exactly.

A differentiable symplectic extension also exists. For $x=k+t$ with integer
$k$ and $0\le t\le1$, interpolate $R_s$ between neighboring integer values
using $w(t)=3t^2-2t^3$ and weights $1-w(t),w(t)$. This odd interpolant is
continuously differentiable because both endpoint slopes vanish. It agrees
with every integer impulse. Drift derivatives and onsite force derivatives
are diagonal. Each spring adds a symmetric block proportional to

$$
\begin{pmatrix}-1&1\\1&-1\end{pmatrix}
$$

to the force derivative. The resulting kick and drift shears preserve the
canonical form everywhere, and their restriction to integer inputs gives
the kernel exactly. This extension is not unique. Literal real-valued
truncation has jumps. Neither bit parity nor reversibility bounds the error
relative to a continuous gravitational trajectory.

## Calling the kernel

See [lattice.h](../csrc/lattice.h) for the ABI. Pass two disjoint,
writable arrays of signed 32-bit integers and their common length.
`LATTICE_AUTO` selects AVX-512F, AVX2 or scalar at runtime. Explicit
unsupported choices return `LATTICE_UNAVAILABLE`. The scalar path handles
ring endpoints and incomplete vectors. No global instruction-set flag is
required.

The limit is $2^{29}-1$ ticks in magnitude at entry and after every shear.
The largest possible difference is below $2^{30}$ in magnitude. Two
truncated spring impulses together have magnitude below $2^{26}$.
Consequently the range test runs before any update can overflow a signed
32-bit lane. Discard both arrays on `LATTICE_RANGE`, since a partially
updated array may already have been written. The Python binding operates
on private copies.
