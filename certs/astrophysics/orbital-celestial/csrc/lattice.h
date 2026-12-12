#ifndef ORBITAL_LATTICE_H
#define ORBITAL_LATTICE_H

#include <stddef.h>
#include <stdint.h>

enum lattice_isa { LATTICE_AUTO, LATTICE_SCALAR, LATTICE_AVX2, LATTICE_AVX512F };
enum lattice_model { LATTICE_HARMONIC, LATTICE_PAIRS };
enum lattice_status { LATTICE_OK, LATTICE_INVALID, LATTICE_UNAVAILABLE, LATTICE_RANGE };

#define LATTICE_LIMIT INT32_C(536870911)

/* Return 1 for a supported path and 0 for an unknown or unavailable path. */
int lattice_supported(int isa);

/*
 * Advance two disjoint n-element arrays of signed ticks in place. Both use
 * the same fixed-point scale. Require n >= 1 and direction in {-1, +1}.
 * Divide each term separately using C11 integer truncation toward zero.
 *
 * Each step is kick, drift, kick. Multiply each increment by direction.
 *   harmonic kick: -q[i]/32
 *   pairs kick:    (q[i-1]-q[i])/32 + (q[i+1]-q[i])/32, periodic indices
 *   drift:         p[i]/16
 *
 * All input and intermediate states must lie in [-LATTICE_LIMIT, LATTICE_LIMIT].
 * LATTICE_RANGE can leave partial updates. Discard the arrays in that case.
 * Other failures leave the state unchanged.
 */
int lattice_run(int isa, int model, int32_t *q, int32_t *p,
                size_t n, size_t steps, int direction);

#endif
