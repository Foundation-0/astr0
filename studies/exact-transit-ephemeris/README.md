# Two transits, four years apart

Two transit times leave ten possible cycle counts in this example. Four
intervening sectors of uninterrupted light leave two. A uniform search
with 100,000 period steps finds neither. The difference matters if we
want to know **when to look again**, the question in
[Long-period transits seen twice](../../AREAS.md#3-long-period-transits-seen-twice-in-tess-an-extension-of-eumemicexoplanets).

**Status.** Controlled synthetic study, awaiting independent review.
The repository survey lists projects but includes no light curves or
ephemeris tables. All times, velocities, fluxes, gaps and corruptions
here are constructed. No telescope data, candidate claims or live
archive queries enter the replay.

## Which follow-up distinguishes the periods?

Measure time in days from the first transit. With a second centre at
$10224/7\pm1/10000$, the two allowed period bands predict different
next centres.

| Revolutions across the gap | Period in days | Next centre in days |
| --- | --- | --- |
| 8 | $1278/7\pm1/80000$ | $11502/7\pm9/80000$ |
| 4 | $2556/7\pm1/40000$ | $12780/7\pm1/8000$ |

A bright sector on days 169–196 would settle the ambiguity by itself,
because the shorter period requires a transit there. Without that sector,
the two periods present different follow-up problems.

* [Timing and exclusions](windows.md) gives the complete interval sweep,
  one witnessing transit for each rejected alias, future contacts, three
  missed grids and a binary64 contact that changes classification.
* [Eccentric orbit fits](orbit.md) lets the epoch, period, amplitude,
  eccentricity vector, depth and duration move. The same ten flux and
  fifteen velocity measurements admit a strict local minimum in each
  period band. Interval bounds separate their losses by at least
  $73416740/10^{12}$. This comparison is local.
* [Outliers and matched nulls](detection.md) asks which period a separate
  follow-up at those two band centres would recover. With 40 of 160 samples
  replaced, Huber scores recovered 26/32 transit and 32/32 circular velocity
  injections. Box least squares and Lomb–Scargle recovered 1/32 and 0/32.
  All six methods had 0/32 false alarms each. The 25% replacement bound
  concerns the Huber scale and scores. A targeted loss of all in-transit
  samples could still hide the signal.

## Replay

From the repository root on Linux with Python 3.10+, GCC with address and
undefined-behaviour sanitizers, and standard shell utilities, run

```sh
sh studies/exact-transit-ephemeris/check.sh
```

The script runs the complete experiment in three isolated Python modes,
including optimisation and warnings as errors. It checks the output
digests and compares every detection row byte for byte with strict C11
at `-O3` and at `-O1 -g -fsanitize=address,undefined`. The C builds
each have to exceed or equal 100,000 scans/s. One scan compares both
periods in both channels with all six methods. Timing goes to standard
error in the engine and is excluded from the comparison.

Each of the 192 paired-channel data sets receives 10,000 within-series
permutations. Holm control at $1/20$ applies separately to each of three
corruption rates under exchangeable nulls. Run
`python3 -I -B studies/exact-transit-ephemeris/detect.py` to inspect the
individual scores, permutation counts and decisions. All generators use
fixed inputs, run on one CPU thread and require no downloads.
