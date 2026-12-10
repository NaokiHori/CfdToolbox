#if !defined(STREAMFUNCTION_H)
#define STREAMFUNCTION_H

#include <stddef.h>
#include "legendre_polynomial.h"
#include "pentadiagonal.h"
#include "tridiagonal.h"

typedef struct {
  pentadiagonal_t mass[PARITY];
  tridiagonal_t stiffness[PARITY];
  double * biharmonic[PARITY];
  pentadiagonal_t mixed_mass[PARITY];
  // left-hand-side system
  pentadiagonal_solver_t * implicit_solver;
} streamfunction_matrices_t;

extern double streamfunction_compute_coefficient_2(
    const size_t wavenumber
);

extern double streamfunction_compute_coefficient_4(
    const size_t wavenumber
);

extern int streamfunction_legendre_polynomial_transform_operators_initialize(
    const size_t spec_nitems,
    const size_t phys_nitems,
    const legendre_polynomial_t * const legendre_polynomial,
    const streamfunction_matrices_t * const streamfunction_matrices,
    legendre_polynomial_transform_operators_t * const transform_operators
);

extern int streamfunction_legendre_polynomial_transform_operators_finalize(
    legendre_polynomial_transform_operators_t * const transform_operators
);

extern int streamfunction_matrices_initialize(
    const size_t nitems,
    streamfunction_matrices_t * const streamfunction_matrices
);

extern int streamfunction_matrices_finalize(
    streamfunction_matrices_t * const streamfunction_matrices
);

#endif // STREAMFUNCTION_H
