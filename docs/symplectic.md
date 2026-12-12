# Exact splitting certificates

Each row gives the Jacobian in canonical order $(q_1,\ldots,q_n,p_1,\ldots,p_n)$.
For a drift of duration $s$, the upper-right block of the identity becomes $sI$.
For a kick, the lower-left block becomes $sF'(q)$. Symmetry of $F'(q)$
makes both shears symplectic. The verifier multiplies the factors in time
order and checks the full product against both identities

$$
J^T\begin{pmatrix}0&I\\-I&0\end{pmatrix}J =
\begin{pmatrix}0&I\\-I&0\end{pmatrix},\qquad \det J=1.
$$

The six methods each have three examples.

| System | Step $h$ | Force or variational equation |
| --- | --- | --- |
| Harmonic | $1/2$ | $F(q)=-q$ |
| Polynomial | $1$ | $F(q)=-9q^2$, starting at $(q,p)=(0,6)$ |
| Linearized Kepler | $1/2$ | $\delta\dot p = (3rr^T-9I)\delta q/3^5$ at $r=(1,2,2)$, unit gravitational parameter |

The polynomial example updates $q,p$ at each stage. The Kepler example
holds the tidal matrix fixed throughout a step. These are local derivative
certificates. A large step can preserve the canonical form and still give
poor trajectory accuracy.

## Order and coefficients

Write $D$ for drift and $K$ for kick. Position Verlet applies half a
drift, a kick and half a drift. Velocity Verlet $S(h)$ interchanges
kick and drift. Both have order two, as does $S(h/2)S(h/2)$.

A symmetric composition of scaled velocity Verlet steps has fourth order
when the weights sum to one and their cubes sum to zero. The first
condition fixes elapsed time. The second removes the leading cubic error.
Symmetry removes even powers in the logarithm. Two real weights cannot
meet both conditions since $a^3+b^3=0$ would imply $a+b=0$.

- **Rational fourth order.** Use four weights of $1/6$, one of $-1/3$
  and four more of $1/6$. The cubic sum is $8/216-1/27=0$.
- **Classical Forest–Ruth–Yoshida.** The three weights are $(a,1-2a,a)$
  with $a=1/(2-\sqrt[3]{2})$. The cubic condition forces
  $1-2a=-\sqrt[3]{2}a$, so rational weights are impossible here.
  Each entry $[x,y,z]$ represents $x+yu+zu^2$ for $u^3=2$, using rational
  arithmetic. All other methods use ordinary rational entries.
- **Two drifts with a force gradient.** A fourth-order rational step
  applies kick, drift, corrected kick, drift and kick, with respective
  weights $1/6,1/2,2/3,1/2,1/6$. The middle force is
  $F+h^2F'F/24$. The tangent includes the derivative of this correction.

The order check expands products of exponentials in noncommuting words.
For every word in $D,K$ of length $k$ up to the declared order, the
coefficient must equal $1/k!$ as in $\exp(h(D+K))$. For the central
corrected kick the generator is $K+h^2[K,[D,K]]/48$, using
$[K,[D,K]]=2KDK-KKD-DKK$. With $D=p\cdot\partial_q$ and
$K=F(q)\cdot\partial_p$, this double commutator acts as
$2(F'F)\cdot\partial_p$.

## Energy and area

For $H=(p^2+\omega^2 q^2)/2$, let $z=(\omega h)^2$. Explicit Euler has
determinant $1+z$ and scales $H$ by exactly $1+z$ each step. Every
nonzero initial state therefore gains energy geometrically for $z>0$.
Velocity Verlet preserves

$$
\widetilde H=\tfrac12[p^2+\omega^2(1-z/4)q^2].
$$

For $0<z<4$, put $c=1-z/4$. Then
$cH\le\widetilde H\le H$, so the physical energy stays within
$[\widetilde H,\widetilde H/c]$ for arbitrarily many steps.
The verifier checks the quadratic forms by matrix congruence for all
states and computes sample ratios from $(1,0)$. For $h=\omega=1$,
$H_n/H_0$ repeats $13/16,13/16,1$ under velocity Verlet and grows as
$2^n$ under Euler.
