# What each verifier checks

[The corpus](../data/certificates.jsonl) consists of sorted-key, compact
ASCII JSON objects, one per line with a final line feed. Rationals use
reduced decimal strings with positive denominators. Integers in a rational
field omit the denominator. Lattice ticks and dimensions use JSON integers.
A line may contain at most 32 KiB. The reader re-encodes every object to
reject duplicate keys and noncanonical encodings. It verifies the claims
before comparing the stream with the complete regenerated sequence.
This catches missing, repeated, reordered and substituted fixtures.

## Independent computations

The Python oracle uses arbitrary-precision integers and fractions. The C
verifier has no generated formulas, calls into Python or shared arithmetic
implementation. [The binding](../src/native.py) flattens validated fields in
ABI order. The two sides share input data, including initial lattice states.

| Record | Python | C11 |
| --- | --- | --- |
| Conic | Cross products, vis-viva and triple product | Radius squared, component determinants, triple product, energy and norm identities |
| Period pair | Circular reference speeds and normalization | Two cubic laws and the cross product of period squares and cubed axes |
| Transfer | Angular momentum, vis-viva, integer square roots | Endpoint energies and rational brackets by integer bisection |
| Equilibrium | Sum the gradient and Hessian contributions | Unit distances, weighted coordinate moments, Jacobi constant and characteristic coefficients |
| Splitting | Reconstruct stages, verify order, canonical form and determinant | Prove the supplied matrix preserves the canonical form |
| Drift | Quadratic forms and both trajectories | Geometric growth and a separate Verlet recurrence |
| Lattice | Scatter opposite edge impulses | Gather neighboring impulses on every available path |

The matrix check alone allows other symplectic matrices. Python binds the
entries to the named system, method and step. Only the combined checker
enforces the full schema. Use `certify.verify(row)` for a single record
after importing from `src`. The command-line checker additionally requires
exact corpus membership and ordering.

## Arithmetic limits

For ordinary analytic records [cert.c](../csrc/cert.c) reduces ratios and
checks operations before evaluation. Numerator magnitudes, denominators
and checked intermediates must fit within $2^{63}-1$. To form a nonexact
root bracket the numerator times $2^{40}$ must also fit. Overflow causes
rejection, including for mathematically valid inputs outside this domain.
The Python orbital reader caps individual rational strings at 256
characters. Drift certificates use at most 64 steps. The lattice reader
caps work at $2^{20}$ site-steps per record.

[form.c](../csrc/form.c) handles matrices of size 2 and 6 over the
rationals and the cubic basis $1,u,u^2$ with $u^3=2$. Each numerator and
denominator can have up to 1,024 decimal digits. The verifier checks the
strict upper triangle of $J^T\Omega J-\Omega$ because this matrix is
alternating. It reduces each coefficient modulo distinct primes exceeding
$10^9$, skipping divisors of denominators.

Let $D$ be the product of all component denominators. In each pairing the
two entries come from distinct columns. Thus $D$ clears all denominators.
Let $B$ be the sum of digit counts of explicit denominators and $M$ the
largest numerator digit count. Each cleared coefficient contains at most
18 products with weights of magnitude at most two, plus the canonical-form
term. Its magnitude is strictly less than $10^{2M+B+2}$. Once the product
of the good primes exceeds this bound, divisibility forces each cleared
integer to vanish. There is no sampling probability.

## Adversarial suites

[Mutation tests](../tests/mutations.py) apply one operator change at each
arithmetic site in specified physical formulas and reverse each signed
edge update separately. They compile local source in memory and replay
the affected checks against the saved fixtures. A changed result or a
failed invariant kills the mutant. The baseline must pass. Compilation
errors and unexpected exceptions fail the suite.

[Corruption tests](../tests/corruptions.py) change rational components,
matrix entries, stability labels, final ticks and momentum totals. Each
well-formed forgery goes to both backends separately. Duplicate keys
exercise the wire reader. The suite counts distinct byte strings and
requires every forgery to fail.
