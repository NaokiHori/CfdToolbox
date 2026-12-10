#include <assert.h>
#include <stdlib.h>
#include "legendre_polynomial.h"
#include "memory.h"
#include "./legendre_polynomial/gaussian_quadrature.h"

int legendre_polynomial_initialize(
    const size_t nitems,
    legendre_polynomial_t * const legendre_polynomial
) {
  double ** const roots = &legendre_polynomial->roots;
  double ** const weights = &legendre_polynomial->weights;
  *roots = memory_alloc(nitems, sizeof(double));
  *weights = memory_alloc(nitems, sizeof(double));
  if (0 != find_gaussian_quadrature(nitems, *roots, *weights)) {
    return 1;
  }
  return 0;
}

int legendre_polynomial_finalize(
    legendre_polynomial_t * const legendre_polynomial
) {
  memory_free(legendre_polynomial->roots);
  memory_free(legendre_polynomial->weights);
  return 0;
}

int legendre_polynomial_to_index(
    const size_t nitems,
    const size_t wavenumber,
    size_t * const index
) {
  assert(0 == nitems % PARITY);
  *index = 0 == wavenumber % PARITY
    ? wavenumber / PARITY
    : wavenumber / PARITY + nitems / PARITY;
  return 0;
}

int legendre_polynomial_to_wavenumber(
    const size_t nitems,
    const size_t index,
    size_t * const wavenumber
) {
  assert(0 == nitems % PARITY);
  *wavenumber = index < nitems / PARITY
    ? PARITY * index
    : PARITY * (index - nitems / PARITY) + 1;
  return 0;
}

int legendre_polynomial_rearrange_columns(
    const size_t nrows,
    const size_t ncolumns,
    double * const operator
) {
  if (0 != ncolumns % PARITY) {
    return 1;
  }
  double * const new_operator = memory_alloc(nrows * ncolumns, sizeof(double));
  for (size_t i = 0; i < nrows; i++) {
    for (size_t j = 0; j < ncolumns; j++) {
      size_t j_rearranged = 0;
      legendre_polynomial_to_index(ncolumns, j, &j_rearranged);
      new_operator[i * ncolumns + j_rearranged] = operator[i * ncolumns + j];
    }
  }
  for (size_t n = 0; n < nrows * ncolumns; n++) {
    operator[n] = new_operator[n];
  }
  memory_free(new_operator);
  return 0;
}

int legendre_polynomial_rearrange_rows(
    const size_t nrows,
    const size_t ncolumns,
    double * const operator
) {
  if (0 != nrows % PARITY) {
    return 1;
  }
  double * const new_operator = memory_alloc(nrows * ncolumns, sizeof(double));
  for (size_t i = 0; i < nrows; i++) {
    size_t i_rearranged = 0;
    legendre_polynomial_to_index(nrows, i, &i_rearranged);
    for (size_t j = 0; j < ncolumns; j++) {
      new_operator[i_rearranged * ncolumns + j] = operator[i * ncolumns + j];
    }
  }
  for (size_t n = 0; n < nrows * ncolumns; n++) {
    operator[n] = new_operator[n];
  }
  memory_free(new_operator);
  return 0;
}

