# Two transits and four bright sectors

A day of continuous coverage in the gap can rule out a whole band of periods.
Take two **synthetic** transit centres, the first fixed at day 0 and the second
in $[G-1/10000,G+1/10000]$ days, where $G=10224/7$. Assume a constant
period in $[110,400]$ days and a loss of light strictly within $1/10$ day of
each centre. The 27-day bright sectors below idealise continuous, complete
sensitivity to any overlap with that loss. An unobserved day gives no veto.

For $n$ cycles between centres the two timings give the closed band

$$B_n = [(G-1/10000)/n,(G+1/10000)/n],\qquad n=4,\ldots,13.$$

Each entry $n/k$ in the last column means that for **every** period in
$B_n$, the centre of transit $k$ falls inside this bright sector.

| Bright interval (days) | Excluded bands and witnessing cycles |
| --- | --- |
| [201, 228] | 7/1, 13/2 |
| [279, 306] | 5/1, 10/2 |
| [384, 411] | 11/3 |
| [473, 500] | 6/2, 9/3, 12/4 |

Only $B_8$ and $B_4$ remain. Write $P_{\star}=2556/7$ days. The sector
[473, 500] alone rejects the band around $P_{\star}/3$. Add a fifth bright
sector [169, 196] to reject the band around $P_{\star}/2$ at its first cycle.
The dates alone admit both of these harmonics.

| Cycles | Surviving period after four sectors (days) | Next centre after the gap (days) |
| --- | --- | --- |
| 8 | [102239993/560000, 102240007/560000] | [920159937/560000, 920160063/560000] |
| 4 | [102239993/280000, 102240007/280000] | [102239993/56000, 102240007/56000] |

The next centre ranges over $(n+1)B_n$ because the same period fixes both
epochs. Extend each end by $1/10$ day for the earliest and latest contacts.
These windows are conditional on the fixed anchor and linear ephemeris.
Timing variations, uncertain duration and missed dips in real light curves
would change the constraints.

## Checking the whole period axis

Run `python3 -I -B windows.py` here. In `period_bands`, a centre interval
$[a,b]$ requires at least one integer $k$ with $kP$ in that interval.
A bright interval $[c,d]$ forbids centres in $(c-h,d+h)$ for half-duration
$h$. Touching a contact is allowed. Cycle zero can be checked immediately.
Reflect the intervals about zero for negative cycles. For either sign, a
projected interval with endpoints $u/k,v/k$ need only be considered for

$$\max(1,\lceil u/P_{\max}\rceil)\le k\le\lfloor v/P_{\min}\rfloor.$$

Sweep the resulting endpoints with one multiplicity per detection and one
for all vetoes. At each cut, process starts of closed intervals and ends of
open intervals to test the cut itself, then the other changes to test the
cell on its right. This preserves isolated solutions and returns maximal
closed bands. For $m$ projected intervals the sweep takes $O(m\log m)$
comparisons and $O(m)$ space.

A second check reconstructs every possible boundary from absolute event
times divided by positive integers. It tests each boundary and one point
between consecutive boundaries, including all claimed output edges. On
these open cells the truth values are constant. The check counts cycles
directly. A closed detection needs $\lceil a/P\rceil\le\lfloor b/P\rfloor$,
and an open veto $(u,v)$ is clear exactly when $\lfloor u/P\rfloor+1\ge v/P$.

## Two numerical witnesses

For a uniform grid $110+290i/M$ with $0\le i\le M$, the following adjacent
indices bracket each **entire** band strictly. The script also enumerates
the nodes by integer arithmetic. This is a counterexample for these grids
and this alignment, with no implication for every offset or adaptive search.

| Steps | Around $B_8$ | Around $B_4$ | Feasible nodes |
| --- | --- | --- | --- |
| 10,000 | 2502–2503 | 8798–8799 | 0/10,001 |
| 50,000 | 12512–12513 | 43990–43991 | 0/50,001 |
| 100,000 | 25024–25025 | 87980–87981 | 0/100,001 |

Separately, put a cadence at $t=10000P_{\star}-1/10+10^{-11}$ days.
Its exact distance to the nearest centre is 0.09999999999 day.
In binary64, converting both inputs and computing
`abs(t - round(t / p) * p)` gives 0.10000000055879354 day.
Even with the right cycle count the classification flips. This deliberately
close contact at a large cycle count tests arithmetic only.
