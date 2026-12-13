# Which of the two periods survives flares?

With a quarter of the samples replaced, the Huber score recovered 26 of
32 injected transit periods and all 32 velocity periods. The raw least
squares searches recovered one and zero respectively. These are controlled
synthetic follow-ups at the two [surviving band centres](windows.md).
They use their own cadence and a circular velocity signal.

| Search | Clean recoveries | 10% | 25% | False alarms at 25% |
|---|---:|---:|---:|---:|
| Box least squares | 32 | 5 | 1 | 0 |
| Box on cell medians | 32 | 31 | 0 | 0 |
| Box on Huber scores | 32 | 32 | 26 | 0 |
| Lomb–Scargle | 32 | 1 | 0 | 0 |
| Sinusoid on cell medians | 32 | 32 | 5 | 0 |
| Sinusoid on Huber scores | 32 | 32 | 32 | 0 |

Each count has denominator 32. A recovery requires both a Holm rejection
and a unique win for the injected period. Every rejected injection picked
the correct period. There were also zero null rejections at 0% and 10%.
Thirty-two trials with no false alarms still allow a nonzero false alarm
probability. The family-wise guarantee comes from the test assumptions.

## Cadence and pairing

Take $P=2556/7$ days and number eight phases from $j=0$ through 7.
At each phase take five independent measurements at the same nominal time
in each of cycles $k=0,1,3,4$, giving 160 samples per channel. The times are
$P(k+\theta_j/(2\pi))$, where

$$
\theta_j=\lfloor j/2\rfloor\pi/2 + (j\bmod 2)\arctan(4/3).
$$

The experiment works directly with phase cells. The integer vectors
$c=5\cos\theta$ and $s=5\sin\theta$ are exact. The transit epoch is known,
so a narrow box covers only cell 0 at $P$ and cells 0 and 4 at $P/2$.
The cadence deliberately oversamples transits. It tests a follow-up
decision over two aliases with a missing year, without the trials factor
of a blind frequency, phase and duration search.

Even-numbered replicates inject $P$, odd ones $P/2$. In arbitrary units,
subtract 10 in transit. Inject velocities $-2s$ or $-10s_2$, where
$s_2=(0,1,0,-1,0,1,0,-1)$ and $\sin(2\theta)=24s_2/25$.
Each paired null uses the same cadence and noise without the injections.
The noise in each channel consists of fair independent signs. Replace
exactly 0, 16 or 40 samples by +100 in flux and independent signs times
100 in velocity. Each channel has its own uniform ordering for replacement,
shared by the pair and nested across rates. These are isolated bright
excursions and velocity outliers. Correlated flares, red noise, unknown
epochs and real survey selection effects remain untested.

## Scores and the replacement boundary

Let $u_j$ be the sum in cell $j$, $T=\sum_j u_j$ and $[x]_+=\max(0,x)$.
The one-sided box least squares scores are

$$
3[T-8u_0]_+^2,\qquad 7[T-4(u_0+u_4)]_+^2.
$$

Both are 3,360 times the reduction in residual sum of squares from fitting
a dimmer in-transit level against a fitted constant. The relative factors
matter because the two boxes have different sample counts.

For velocity let $c_2=(1,0,-1,0,1,0,-1,0)$. The doubled-angle cosine is
$c_2-7s_2/25$, so $c_2,s_2$ span the second sinusoid. Both pairs are
orthogonal to the intercept, with squared norms 100 for $c,s$ and 4 for
$c_2,s_2$. The floating-mean Lomb–Scargle scores are

$$
(u\cdot c)^2+(u\cdot s)^2,\qquad
25\big((u\cdot c_2)^2+(u\cdot s_2)^2\big).
$$

Both equal 2,000 times the reduction in residual sum of squares.
For each search the median variant substitutes twice the median of each
original 20-sample cell for its sum, before comparing the two periods. A cell can have ten or more replacements even when only
40 of 160 values are corrupt. Recomputing the medians under permutation
includes those events in the null tail.

For the Huber variant, set $z_i=2(y_i-\mathrm{median}(y))$ across one
series. Use $h=\max(20, |z|_{(120)})$ with one-based order statistics.
Sum $\max(-h,\min(h,z_i))$ in each cell. This is a Huber score at a
robust null location. The floor is twice the nominal signal scale.
The median and clip remain fixed under shuffling.

Under any 40 replacements, at least 120 clean values remain in
$[-11,11]$. The median stays there too, so $h\le44$ and even arbitrarily
large contaminants have bounded contributions. With 41 equal, unbounded
replacements on an otherwise zero series, the 120th residual diverges.
The upper trim thus tolerates 25% replacement, with first possible
explosion at 41/160. This bound on scale and scores cannot guarantee
recovery under targeted corruption. Twenty replacements could erase every
sample of the longer-period transit.

## Calibration and replay

For every series, shuffle all 160 values against its fixed times 10,000
times. Each draw uses a fresh Fisher–Yates permutation, shared across
series for paired comparisons. Refit both periods and count shuffled maxima
at least as high as the observed maximum. Use $(1+\mathrm{count})/10001$.
Under an exchangeable null with independent uniform draws, the observed
maximum and resampled maxima are exchangeable, giving conservative ranks
with ties. The fixed-seed replay simulates this randomisation with
xorshift32 and rejection of incomplete residue classes.

At each corruption rate, Holm tests one family of $32\times2\times6=384$
hypotheses, including the controls. In ascending order, reject while
$20(1+\mathrm{count})\times\mathrm{remaining}\le10001$ and stop at the
first failure. A first true-null rejection would require a true-null
p-value no greater than $1/(20m_0)$ for $m_0$ true nulls. The union bound
therefore limits the family-wise probability to $1/20$ even with shared
permutations. This control is per rate and concerns false detections,
without a separate error guarantee for period choice.

[The Python check](detect.py) packs 192 series into 16-bit lanes.
For 20 samples the offset sums are at most 4,000 and each threshold count
at most 20. Counts above each distinct value determine both middle ranks.
For signed contrasts, the box bound is $14\times20\times100=28000$ and
the velocity bound is $5(40\times100+120\times11)=26600$ for raw data.
The Huber and median velocity bounds are $24\times20\times44$ and
$24\times200$. All fit after adding 32,768, and squaring follows unpacking.
Balanced noise fixtures check both aliases, the trim and Holm boundaries.
[An independent fit](test_bounds.py) reconstructs the phase cells from the
band centres. It checks all observed raw scores against the two fitted
levels and the full two-column sinusoid normal equations.

[The C check](detect.c) uses direct cell histograms. One timed scan covers
both periods, all six scores and both 160-sample channels. Timing includes
the shuffles and exceedance counts across $192\times10001$ scans,
excluding sample preparation, Holm and printing. Standard output gives
each rate, replicate, injection flag, method, both observed scores,
exceedance count, sum of shuffled maxima and rejection flag, followed by
the correct, wrong-or-tied and false alarm counts per rate and method.
Only timing goes to standard error.
