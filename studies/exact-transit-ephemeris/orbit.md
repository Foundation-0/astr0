# Can an eccentric orbit fit the half-period alias?

Yes, in the sense of a strict local minimum. On the same synthetic flux
and velocity samples, four revolutions give a lower loss than eight by at
least $73416740/10^{12}$. The two minima persist when the time equation
uses the physical Kepler law. Neither conclusion needs an assumption about
where a floating-point optimiser would stop.

| Cycles | Period enclosure (days) | $e\cos\omega$ | $e\sin\omega$ | Loss × $10^{12}$ |
| --- | --- | --- | --- | --- |
| 4 | [365.1428571419, 365.1428571420] | [0.0783011, 0.0783012] | [0.4698831, 0.4698832] | [4057, 4059] |
| 8 | [182.5714285557, 182.5714285558] | [0.0794915, 0.0794916] | [0.2337224, 0.2337225] | [73420798, 73420902] |

The bounds are rounded outwards. The separation uses the unrounded endpoints.
Run `python3 -I -B orbit.py` here for the input velocities, box centres and
bounds. [The arithmetic](enclose.py) uses integers at a scale of $2^{128}$
with directed floor and ceiling, and fractions for matrix inversion.
There are no floating-point operations in the proof.

## One loss on two parts of the period axis

Use $P_*=2556/7$ days and $G=4P_*$. Unlike the [fixed anchor](windows.md),
both transit times can move in this fit. For $n=4,8$ use coordinates
$(u,v,K,a,b,D,W)$ with $t_0=a/20$ and $P=(G+b/20-t_0)/n$.
Here $a,b$ are timing displacements in units of the nominal ingress time.
The two maps are locally invertible and describe the same periodic loss
near different periods. The whole fitted period boxes lie inside the
corresponding fixed-anchor bands. The fitted centres stay within $10^{-4}$
day of 0 and $G$, and no fitted dip intersects any of the four bright sectors.

At offsets $(-5,-3,0,3,5)/40$ days from each of 0 and $G$, take synthetic
flux deficits $(0,1/2,1,1/2,0)$. For distance $d$ to the nearest conjunction
the fitted deficit is

$$
D\max(0,\min(1,2(1-d/(W/10)))).
$$

This is a box with linear ingress and egress. The code checks the choice
of conjunction and smooth piece throughout each box. Sum the squared
flux and velocity residuals in their respective normalised units and
add $(D-1)^2+(W-1)^2$. These penalties regularise depth and duration.
They do not constrain eccentricity or period. The model assumes an
edge-on orbit, known velocity zero point and a phenomenological duration
independent of the stellar density.

[VISITS](orbit.py) gives 15 velocity times as pairs $(j,d)$ denoting
$jP_*+d$ days, with $j=0,2,4$. Generate them at $P=P_*,t_0=0,K=1$,
$u=1/24,v=1/4$, then round to the nearest $10^{-4}$.
As a cross-check, a second calculation bisects the time equation in
coordinates $(e\cos E,e\sin E)$ and uses the true-anomaly velocity
formula. Both endpoints of both velocity enclosures must give the same
rounded data at every visit.

## The rational orbit and its clock

Write $h=e\cos\omega$, $k=e\sin\omega$ and $\beta=\sqrt{1-e^2}$.
On the open unit disc use the rational chart

$$
(h,k,\beta)=\frac{(2u,2v,1-u^2-v^2)}{1+u^2+v^2}.
$$

Its inverse is $(h,k)/(1+\beta)$. At inferior conjunction
$\nu+\omega=\pi/2$ for true anomaly $\nu$. With eccentric longitude
$F=E+\omega$ the conjunction coordinates are

$$
C_0=\cos F_0=\frac{h(1+k/(1+\beta))}{1+k},\qquad
S_0=\sin F_0=1-\frac{h^2}{(1+\beta)(1+k)}.
$$

The Weierstrass variable $z=\tan((F-F_0)/2)$ rotates $(C_0,S_0)$ into
$(C,S)$ using cosine $(1-z^2)/(1+z^2)$ and sine $2z/(1+z^2)$.
With $R=hC+kS=e\cos E$ the radial velocity is

$$
V=K[\cos(\nu+\omega)+h]
=K\beta\frac{C-hR/(1+\beta)}{1-R}.
$$

The rotation alone leaves a transcendental time equation. Subtract
the mean anomaly at conjunction, remove $jn/4$ full revolutions from
the elapsed phase to get $m=(t-t_0)/P-jn/4$, and solve

$$
H=2\arctan z-h(S-S_0)+k(C-C_0)-2\pi m=0.
$$

For a rational-coefficient system substitute
$A(z)=\sum_{i=0}^{95}(-1)^i z^{2i+1}/(2i+1)$ and
$\pi_A=16A(1/5)-4A(1/239)$. Each time residual and the velocity and
transit residuals are now rational functions of the parameters and
auxiliary $z$ values. Their roots need not be rational.

To cover the physical equation as well, use $L=5/8$ and restrict
$|z|\le L$. The alternating-series remainder bounds the value error by
$L^{193}/193$. Since $A'=(1-(-z^2)^{96})/(1+z^2)$, the first derivative
error is at most $L^{192}$ and the second at most
$192L^{191}+2L^{193}$. The code encloses all three by $194L^{191}$ and
uses the same bound in Machin's identity for $\pi$. Both clocks are
monotone in the certified chart. For each visit the endpoint signs
bracket a root and the code bounds

$$
H_z=2(1-R)/(1+z^2)
$$

away from zero, allowing twice the derivative error for the finite
series. Interval Newton intersections shrink this bracket. Differentiate
$H=0$ once holding $z$ fixed to obtain $z_i=-H_i/H_z$. Differentiate
again with those first derivatives and $z_{ij}$ temporarily zero.
Dividing the resulting second derivative by $-H_z$ supplies $z_{ij}$.
This carries time dependence through the full loss Hessian.

## Inclusion and strict minima

Rounded Newton steps propose centres $x$. Each verification starts over
on $X=x+[-r,r]^7$ with $r=10^{-10}$. Let $B$ be the exact inverse of the
midpoint of the Hessian enclosure at $x$, $g$ the loss gradient and
$J$ its Hessian. The Krawczyk enclosure is

$$
x-Bg(x)+(I-BJ(X))(X-x).
$$

| Cycles | Upper bound on $\lVert I-BJ(X)\rVert_\infty$ | Upper bound on $\lVert Bg(x)\rVert_\infty$ | Interior slack at least | Smallest LDL pivot at least |
| --- | --- | --- | --- | --- |
| 4 | $7658/10^9$ | $5/10^{20}$ | $999992/10^{16}$ | 0.3246 |
| 8 | $3010/10^9$ | $5/10^{20}$ | $999996/10^{16}$ | 0.4907 |

Slack is $r(1-\lVert I-BJ(X)\rVert_\infty)-\lVert Bg(x)\rVert_\infty$.
Strict inclusion and contraction of $y\mapsto y-Bg(y)$ give one
stationary point in each box for each clock. Symmetric interval
elimination gives seven positive pivots throughout each box, so both
points are strict local minima. The loss comparison is between these
two boxes only. Other stationary points and other period ranges have
not been excluded.
