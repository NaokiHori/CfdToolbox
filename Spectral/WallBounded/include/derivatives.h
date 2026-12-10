#if !defined(DERIVATIVES_H)
#define DERIVATIVES_H

#include <stddef.h>
#include "legendre_polynomial.h"
#include "transform.h"

typedef struct {
  double * spec_x_derivative;
  double * phys_x_derivative;
  double * phys_y_derivative;
} temperature_derivatives_t;

typedef struct {
  double * spec_x_derivative;
  double * spec_x_derivative_2;
  double * spec_x_derivative_3;
  double * phys_x_derivative;
  double * phys_x_derivative_3;
  double * phys_y_derivative;
  double * phys_y_derivative_3;
  double * phys_x_derivative_y_derivative_2;
  double * phys_x_derivative_2_y_derivative;
} streamfunction_derivatives_t;

extern int temperature_derivatives_initialize(
    const size_t spec_nitems[NDIMS],
    const size_t phys_nitems[NDIMS],
    temperature_derivatives_t * const derivatives
);

extern int temperature_derivatives_finalize(
    temperature_derivatives_t * const derivatives
);

extern int streamfunction_derivatives_initialize(
    const size_t spec_nitems[NDIMS],
    const size_t phys_nitems[NDIMS],
    streamfunction_derivatives_t * const derivatives
);

extern int streamfunction_derivatives_finalize(
    streamfunction_derivatives_t * const derivatives
);

extern double compute_angular_wavenumber(
    const size_t nx,
    const double x_length,
    const size_t i
);

extern int differentiate_in_x(
    const double x_length,
    const size_t * const nitems,
    const double * const original,
    double * const differentiated
);

extern int temperature_compute_derivatives(
    transform_t * const transform,
    const double x_length,
    const legendre_polynomial_transform_operators_t * const operators,
    const double * const spec_temperature,
    temperature_derivatives_t * const derivatives
);

extern int streamfunction_compute_derivatives(
    transform_t * const transform,
    const double x_length,
    const legendre_polynomial_transform_operators_t * const operators,
    const double * const spec_streamfunction,
    streamfunction_derivatives_t * const derivatives
);

#endif // DERIVATIVES_H
