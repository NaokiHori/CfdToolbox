#if !defined(LEGENDRE_POLYNOMIAL_H)
#define LEGENDRE_POLYNOMIAL_H

#include <stddef.h>

// even odd wavenumbers are stored / handled separately
#define PARITY 2

typedef struct {
  double * roots;
  double * weights;
} legendre_polynomial_t;

typedef struct {
  double * forward;
  double * backward;
  // forward transform without inverse mass matrix
  double * forward_weak;
  // compute derivative in physical space
  double * derivative;
  double * derivative_2;
  double * derivative_3;
} legendre_polynomial_transform_operators_t;

extern int legendre_polynomial_initialize(
    const size_t nitems,
    legendre_polynomial_t * const legendre_polynomial
);

extern int legendre_polynomial_finalize(
    legendre_polynomial_t * const legendre_polynomial
);

extern int legendre_polynomial_to_index(
    const size_t nitems,
    const size_t wavenumber,
    size_t * const index
);

extern int legendre_polynomial_to_wavenumber(
    const size_t nitems,
    const size_t index,
    size_t * const wavenumber
);

extern int legendre_polynomial_rearrange_columns(
    const size_t nrows,
    const size_t ncolumns,
    double * const operator
);

extern int legendre_polynomial_rearrange_rows(
    const size_t nrows,
    const size_t ncolumns,
    double * const operator
);

#endif // LEGENDRE_POLYNOMIAL_H
