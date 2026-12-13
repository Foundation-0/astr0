# Lane–Emden identities and stability

The model is a spherical, nonrotating Newtonian fluid with nonnegative
density, a regular center and no external pressure. A finite stellar radius
is the first zero of the pressure. The algebra below explains how the
rational identities imply statements about real solutions. In particular,
a finite grid of residuals alone cannot establish positivity on a half-line
or convergence at infinity.

## Regular solutions

Write $x=\xi$ and $\mu=-x^2\theta'$. For $n\ge0$, the Lane–Emden equation
$(x^2\theta')'=-x^2\theta^n$ with regular central data gives

$$
\theta(0)=1,\qquad \theta'(0)=0,\qquad
\mu(x)=\int_0^x t^2\theta(t)^n\,dt,\qquad
\theta(x)=1-\int_0^x \frac{\mu(t)}{t^2}\,dt.
$$

This integral equation is locally contractive near $\theta=1$.
On $[0,h]$ its kernel has norm $h^2/6$, and $y^n$ is Lipschitz near 1.
While $\theta$ is positive, it decreases and $0<\mu(x)\le x^3/3$ for $x>0$.
Thus the regular solution continues up to a first zero or for all $x>0$.

### Formal coefficients

Set $z=x^2$, $A=\sum a_k z^k$ and $B=A^n=\sum b_k z^k$ with $a_0=b_0=1$.
The radial Laplacian of $x^{2k+2}$ is $(2k+2)(2k+3)x^{2k}$. The ODE
and $AB'=nBA'$ in the variable $z$ give

$$
a_{k+1}=-\frac{b_k}{(2k+2)(2k+3)},\qquad
k b_k=\sum_{j=1}^k ((n+1)j-k)a_j b_{k-j}\quad(k\ge 1).
$$

Independently, $b_k$ is the coefficient of $z^k$ in
$\sum_{j=0}^k \binom{n}{j}(A-1)^j$. Higher powers start above degree $k$.
In particular,

$$
A=1-\frac{z}{6}+\frac{nz^2}{120}
-\frac{n(8n-5)z^3}{15120}+O(z^4).
$$

A residual at degree $2k$ requires the coefficient at degree $2k+2$.
The last coefficient used to close a recurrence is distinct from the last
verified residual. These are formal identities for
$n\in\{0,1,3/2,2,3,4,5\}$ and give no global convergence guarantee.

### Uniform density, $n=0$

Taking the source as 1 throughout the interior gives
$\theta=1-x^2/6$, $\theta''+2\theta'/x+1=-1/3-2/3+1=0$,
and $\mu=x^3/3$. The quotient at the origin uses its continuous extension.
At the first zero $x_1^2=6$ and $x_1\theta'(x_1)=-2$.
The central to mean density ratio is $x_1^3/(3\mu(x_1))=1$.

### The spherical Bessel solution and its first zero, $n=1$

The function $y=x\theta$ satisfies $y''+y=0$, $y(0)=0$ and $y'(0)=1$.
Thus $y=\sin x$, and the first positive zero is $\pi$. The coefficients
$a_k=(-1)^k/(2k+1)!$ satisfy $(2k+2)(2k+3)a_{k+1}+a_k=0$,
including $k=15$ using $a_{16}$.

Let $S_j=\sum_{k=0}^j a_k x^{2k}$. For $0<x^2<10$, term magnitudes
decrease from $k=1$ onward since their successive ratio is
$x^2/((2k+2)(2k+3))$. The alternating tail gives
$S_{15}<\theta<S_{16}$. Direct rational substitution gives

$$
S_{15}(314159/100000)>0,\qquad
S_{16}(314160/100000)<0.
$$

To rule out an earlier crossing, the successive magnitude ratio in
$\theta'(x)/x$ is $x^2/(2k(2k+3))$ for $k\ge1$.
Consequently $\theta'(x)/x\le -1/3+x^2/30<0$ throughout this interval.
The endpoint signs therefore give $314159/100000<\pi<314160/100000$
without assuming a decimal value of $\pi$.

#### Cancellation near the first root

Let $f$ round to binary32, nearest with ties to even. Use $q=f(-x^2)$
and initialize $p=s=1$. For $k=1,\ldots,16$ apply, in order,

$$
t=f\big(f(q\,f(1/(2k+1)!))\,p\big),\qquad
s=f(s+t),\qquad p=f(pq).
$$

| Input bits | Exact input | Rational bound | Final bits | Sign of $s$ |
| --- | --- | --- | --- | --- |
| `0x40490fda` | $6588397/2097152$ | $S_{15}>0$ | `0xb0cbdfbe` | negative |
| `0x40490fdb` | $13176795/4194304$ | $S_{16}<0$ | `0x330f7577` | positive |

Both inputs are exactly representable. Each exact partial sum $S_{16}$
has the sign of the infinite series. The two reversals arise from rounding
in this evaluation order.

### Plummer sphere, $n=5$

Set $D=3+x^2$ and $u=\theta^2=3/D$, taking the positive branch.
Then $u'=-6x/D^2$ and $u''=-6/D^2+24x^2/D^3$.
Multiplication of $\theta''+2\theta'/x+\theta^5$ by $4u^{3/2}$ yields

$$
2uu''-(u')^2+4uu'/x+4u^4
=\frac{-108D+108x^2+324}{D^4}=0.
$$

Here $u'/x$ extends to the center. The central data follow from $u(0)=1$
and $u'(0)=0$. The coefficients are $\binom{-1/2}{k}/3^k$.
Since $D>0$, the surface lies at infinity. The mass obeys

$$
\mu^2=\frac{x^4(u')^2}{4u}
=\frac{3x^6}{D^3}<3,\qquad
(\mu^2)'=\frac{54x^5}{D^4}.
$$

The leading coefficient ratio gives limit 3 for $\mu^2$.
The sign of $\mu$ fixes the mass limit as $\sqrt{3}$.

## Which indices have a surface?

Define the Pohozaev expression

$$
F=x^3\left(\frac{(\theta')^2}{2}+\frac{\theta^{n+1}}{n+1}\right)
+\frac{x^2\theta\theta'}{2}.
$$

Differentiation and substitution of $\theta''=-2\theta'/x-\theta^n$
give $F'=(5-n)x^2\theta^{n+1}/(2(n+1))$. At the center $F=0$.
At any finite first zero, $F=\mu^2/(2x)>0$. Thus **every regular
solution with $n\ge5$ has infinite radius**.

For the converse, suppose the solution stays positive. Monotonicity gives
$\mu\ge x^3\theta^n/3$, hence $-\theta'\ge x\theta^n/3$.
This forces the limit of $\theta$ to be zero and implies

$$
\theta(x)=\int_x^\infty \frac{\mu(t)}{t^2}\,dt\ \ge\ \frac{\mu(x)}x.
$$

For $n<1$ the differential inequality gives
$\theta^{1-n}\le 1-(1-n)x^2/6$, impossible at large $x$.
For $n=1$ the first root was found above. For $1<n<5$,

$$
\theta\le(1+(n-1)x^2/6)^{-1/(n-1)},\qquad
F\le x\theta^2/2+x^3\theta^{n+1}/(n+1).
$$

The upper bound tends to zero since $(n-5)/(n-1)<0$, contradicting
strict increase of $F$ from zero.

## Hydrostatics and homology

Let $m(r)$ be enclosed mass, $dm=4\pi r^2\rho\,dr$ and
$dP/dr=-Gm\rho/r^2$. For $n>0$, take $P=K\rho^\gamma$ with
$\gamma=1+1/n$ and constant $K>0$. Substitution of

$$
r=\alpha x,\qquad \rho=\rho_c\theta^n,\qquad
\alpha^2=\frac{(n+1)K}{4\pi G}\rho_c^{(1-n)/n},
\qquad m=4\pi\alpha^3\rho_c\mu
$$

gives the regular equation above. For $0<n<5$, evaluate at $x_1$.
At fixed $K,G,n$ the exponents of $\rho_c$ in $R,M$ are
$(1-n)/(2n),(3-n)/(2n)$ respectively. Thus $M^{n-1}R^{3-n}$
is constant along the equilibrium sequence.
[Polytropes, equations 10–18](https://www.astro.princeton.edu/~gk/A403/polytrop.pdf#page=2)
gives the dimensional normalization.

- $n=1$ fixes $R$ independently of $M$.
- $n=3/2$ fixes $MR^3$ and gives $R\propto M^{-1/3}$.
- $n=3$ fixes $M=4\pi(K/(\pi G))^{3/2}\mu(x_1)$ independently of $R$.

For the ultrarelativistic electron equation of state, composition fixes
$K$ and the last mass is the ideal Chandrasekhar mass. Within the $n=3$
family no larger mass can be supported by changing the central density.
A fixed mass in this family alone gives no numerical limit for arbitrary
equations of state. See [Chandrasekhar's ideal white dwarf calculation](https://articles.adsabs.harvard.edu/pdf/1931ApJ....74...81C).

### Central pressure

For any finite sphere in this model, division of the two hydrostatic
equations gives

$$
P_c=\frac G{4\pi}\int_0^M\frac{m}{r(m)^4}\,dm
\ \ge\ \frac{GM^2}{8\pi R^4}.
$$

The inequality uses $r(m)\le R$. Non-increasing density also gives
$m/r^3\ge M/R^3$ because the mean density inside $r$ decreases outward.
With $v=m/M$, the stronger lower bound is

$$
P_c\ge \frac{GM^2}{4\pi R^4}\int_0^1 v^{-1/3}\,dv
=\frac{3GM^2}{8\pi R^4}.
$$

The uniform sphere attains the stronger bound exactly. These
[Newtonian pressure inequalities](https://inpp.ohio.edu/~meisel/ASTR4201/file/StellarStructureAndEvolution_OnnoPols2011.pdf#page=16)
require no relativistic compactness assumption.

For the pressure test profiles $\rho/\rho_c=1-b(r/R)^2$, $0\le b\le1$,
direct integration gives

$$
\frac{8\pi R^4 P_c}{GM^2}
=\frac{2(1/6-2b/15+b^2/30)}{(1/3-b/5)^2}
=3+\frac{2b(5-2b)}{75(1/3-b/5)^2}.
$$

### Virial theorem and Betti–Ritter binding energy

Write $\Pi=\int P\,dV$ and $\Omega=-\int_0^M Gm\,dm/r$.
Integrate $4\pi r^3 P'$ from the center to the surface. The surface
term vanishes and $\Omega=-3\Pi$. For $0<n<5$ the enthalpy
$h=\int_0^P dP/\rho=(n+1)P/\rho$ satisfies $h+\Phi=-GM/R$
where $\Phi$ is the gravitational potential vanishing at infinity.
Integrating over mass and counting each interacting pair twice gives

$$
(n+1)\Pi+2\Omega=-GM^2/R,\qquad
\Omega=-\frac{3}{5-n}\frac{GM^2}{R}.
$$

With internal energy density $P/(\gamma-1)$ the total energy is

$$
U=n\Pi,\qquad E=U+\Omega
=\frac{3\gamma-4}{3(\gamma-1)}\Omega
=-\frac{3-n}{5-n}\frac{GM^2}{R}.
$$

At $n=0$, $m=M(r/R)^3$ directly gives $\Omega=-3GM^2/(5R)$.
Setting $U=0$ corresponds to the limit $n\to0^+$ of this energy convention.
The incompressible fluid has no finite $\gamma=1+1/n$.

## Stability and collapse

A fixed-mass displacement $r\mapsto\lambda r$ changes density by
$\lambda^{-3}$. Take the adiabatic exponent to equal the constant
equilibrium exponent $\gamma$, and put $b=3(\gamma-1)=3/n$.
The virial theorem at equilibrium gives $bU=|\Omega|$, so

$$
E(\lambda)=U\lambda^{-b}+\Omega\lambda^{-1},\qquad
E'(1)=0,\qquad E''(1)=(b-1)|\Omega|=\frac{3-n}{n}|\Omega|.
$$

For $0<n<3$ the equilibrium is a strict minimum with $E(1)<0$.
For $n=3$ the energy is identically zero along the displacement.
For $3<n<5$ it is a strict maximum with $E(1)>0$.
Indeed $E'(\lambda)=|\Omega|\lambda^{-2}(1-\lambda^{1-b})$.
In the last case contraction lowers the energy without bound as
$\lambda\to0^+$, while expansion lowers it toward zero.

To extend the sign test to linear radial modes, write the displacement as
$\epsilon r\eta(r)$, regular at the center with the free surface condition.
The volume ratio is $J=(1+\epsilon\eta)^2(1+\epsilon(\eta+r\eta'))$.
Differentiate $\int J^{1-\gamma}P\,dV/(\gamma-1)$ and
$-\int Gm\,dm/[r(1+\epsilon\eta)]$ twice at zero. Hydrostatic balance
gives the second variation

$$
\int\left[P\{\gamma(3\eta+r\eta')^2-6\eta^2-4r\eta\eta'\}
+2rP'\eta^2\right]dV
=4\pi\int_0^R
\left[\gamma P r^4(\eta')^2-(3\gamma-4)r^3P'\eta^2\right]dr.
$$

The difference of the radial integrands, after factoring out $4\pi$, is
the derivative of $(3\gamma-2)r^3P\eta^2$. For regular trial
functions the boundary term vanishes. Divide this form by
$4\pi\int_0^R \rho r^4\eta^2\,dr$ to obtain the Rayleigh quotient.
Its minimum gives the lowest squared radial frequency.
See [Ogilvie, radial oscillations of a star](https://www.damtp.cam.ac.uk/user/examples/3A1d.pdf#page=1).

- For $\gamma>4/3$, the quotient is at least $(3\gamma-4)GM/R^3>0$
  by the mean density inequality. The radial modes are linearly stable.
- For $\gamma=4/3$, constant $\eta$ spans the neutral mode.
- For $\gamma<4/3$, a nonzero constant trial function makes the quotient
  negative. A growing radial mode exists. Linear instability does not
  determine the nonlinear fate of each perturbation.

For $n=0$ incompressibility requires $3\eta+r\eta'=0$.
Regularity forces $\eta=0$, so a radial compression is inadmissible.
The positive curvature diverges in the limit $n\to0^+$ at fixed $GM^2/R$.

## Energy without a finite surface

At $n=5$ the compact binding coefficient has a pole. Use the Plummer
scale $a=\sqrt{3}\alpha$ and $s=r/a$. The mass profile gives
$m/M=s^3/(1+s^2)^{3/2}$, so

$$
\Omega=-\frac{3GM^2}{a}\int_0^\infty\frac{s^4}{(1+s^2)^4}\,ds
=-\frac{3\pi}{32}\frac{GM^2}{a}.
$$

With $s=\tan t$ the integral becomes
$\int_0^{\pi/2}(\sin^4 t-\sin^6 t)\,dt=3\pi/16-5\pi/32=\pi/32$.
The pressure decays as $r^{-6}$, so $r^3P\to0$ and the virial integral
also converges.

For **$n>5$**, $F$ decreases strictly from zero. Suppose
$I=\int_0^\infty\mu^2/x^2\,dx$ were finite. Cauchy–Schwarz in the
tail formula for $\theta$ would give

$$
0\le \mu(x)\theta(x)\le x\theta(x)^2
\le \int_x^\infty\frac{\mu(t)^2}{t^2}\,dt\longrightarrow0.
$$

Then $F\ge-\mu\theta/2$ would contradict strict decrease from zero.
Thus $I$ diverges, which also precludes bounded $\mu$. For every cutoff
$X$ integration by parts gives

$$
2\int_0^X\frac{\mu\mu'}x\,dx=\frac{\mu(X)^2}X+\int_0^X\frac{\mu^2}{x^2}\,dx,
\qquad
\int_0^X\theta\mu'\,dx=\theta(X)\mu(X)+\int_0^X\frac{\mu^2}{x^2}\,dx.
$$

The left sides are positive multiples of the gravitational energy
magnitude and the pressure integral inside the cutoff. Both diverge.
The truncated virial identity retains its boundary term, giving
$E(<r)=(n-3)\Pi(<r)+4\pi r^3P(r)\to+\infty$ for the self-energy
and internal energy of those shells. The finite Plummer energy is
specific to the boundary case $n=5$ among these infinite configurations.
