#if !defined(TEMPERATURE_H)
#define TEMPERATURE_H

#include <stddef.h>
#include "legendre_polynomial.h"
#include "pentadiagonal.h"
#include "tridiagonal.h"

typedef struct {
  tridiagonal_t mass[PARITY];
  double * stiffness[PARITY];
  pentadiagonal_t mixed_mass[PARITY];
  // left-hand-side system
  tridiagonal_solver_t * implicit_solver;
} temperature_matrices_t;

extern int temperature_legendre_polynomial_transform_operators_initialize(
    const size_t spec_nitems,
    const size_t phys_nitems,
    const legendre_polynomial_t * const legendre_polynomial,
    const temperature_matrices_t * const temperature_matrices,
    legendre_polynomial_transform_operators_t * const transform_operators
);

extern int temperature_legendre_polynomial_transform_operators_finalize(
    legendre_polynomial_transform_operators_t * const transform_operators
);

extern int temperature_matrices_initialize(
    const size_t nitems,
    temperature_matrices_t * const temperature_matrices
);

extern int temperature_matrices_finalize(
    temperature_matrices_t * const temperature_matrices
);

#endif // TEMPERATURE_H
