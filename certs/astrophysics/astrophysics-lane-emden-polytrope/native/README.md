# Native checks

The executable constructs bounded integer rows independently of the JSONL files.
Each row has 14 inputs and eight signed 64-bit outputs. Six outputs must vanish.
The other two classify the energy and the homologous stability boundary.

## Cleared equations

Write $x=p/q$, $Y=q^2$ and $H=p^2+3Y$. At the centre use the continuous
extension of $\theta'/x$. The two differential checks use
$\theta''+2\theta'/x+\theta^n=0$.

* For $n=0$, store $S_0=3Y\theta'/x=-Y$ and $D_0=3Y\theta''=-Y$.
  Multiplying the ODE by $3Y$ gives $D_0+2S_0+3Y$.
* For $n=5$, store $S_5=H\theta'/(x\theta)=-Y$ and
  $D_5=H^2\theta''/(Y\theta)=2p^2-3Y$.
  Since $\theta^4=9Y^2/H^2$, multiplying the ODE by $H^2/\theta$
  gives $YD_5+2HS_5+9Y^2$.
* For $n=1$, scale the consecutive series coefficients by $s(2k+3)!$
  for an integer $s>0$. Only the numerators
  $A=(-1)^ks(2k+2)(2k+3)$ and $B=(-1)^{k+1}s$ enter the check
  $A+(2k+2)(2k+3)B$. Cancellation before multiplication avoids storing
  a factorial. The last row index $k=15$ checks degree 30 using degree 32.

For $n=a/b$ with $0\le a<5b$, take an integer energy scale $t=GM^2/R>0$.
Store $w=(5b-a)\Omega=-3bt$ and $u=(5b-a)U=at$. The remaining residuals are
$w+3bt$, $3bu+aw$ and $u+w+(3b-a)t$. The energy sign comes from $u+w$.
The stability sign comes from $3(a+b)-4a=3b-a$, positive for a restoring
homologous variation. At $a=0$ this latter sign is the right limit.
No finite adiabatic exponent is assigned to the incompressible endpoint.

## Integer bounds

The generator and its single-field perturbations stay within the bounds
below. These kernels are internal and accept only these bounded rows.

* $0\le p<2^{13}$ and $1\le q<2^{13}$. Thus $Y<2^{26}$, $2H<2^{29}$
  and all stored derivative magnitudes are below $2^{28}$.
  The absolute sum of the three Plummer terms is below $2^{57}$.
* $0\le k\le15$ and $1\le s\le 2^{29}$. The factor is at most 1056.
  Even with a unit perturbation, $|B|<2^{30}$ and each term in the
  recurrence has magnitude below $2^{40}$.
* $1\le b\le 2^{15}$, $0\le a<5b$ and $1\le t\le 2^{13}$.
  This gives $|w|<2^{30}$ and $|u|<2^{31}$. The absolute sum of the
  virial terms is below $2^{49}$.

Each vector product multiplies signed 32-bit factors into a signed 64-bit
lane. The large numerator $A$ enters only a 64-bit addition. Both widths
use the widening multiply instruction. AVX-512F needs no additional
AVX-512 extensions.

## Test and timing protocol

The executable always runs the scalar implementation. Runtime CPU feature
checks enable AVX2 and AVX-512F on supported x86 systems. Both vector paths
use the scalar loop for a final incomplete group. An independent reference
calculation propagates errors in the analytic derivatives and energies and
expands the series factor. It also checks that the two signs oppose each
other on valid rows.

The test compares every output with this reference on 512 batches of
128 rows and on every shorter prefix of a batch. Sentinels check for writes
past the prefix. Each of the 14 fields at each of 128 positions is then
changed by one unit. Each of the 1,792 faults must produce a nonzero
residual in exactly the changed row, both in a full batch and in a prefix
ending at that row.

`--bench` runs after verification. Each timed sample processes the same
cache-resident batch of 128 rows 32,768 times through a volatile function
pointer. Generation, warmup and result checks take place outside the timer.
The order rotates over nine trials. Reported speedups divide median scalar
time by median engine time. These timings measure the arithmetic kernels
on one thread, excluding file processing.
