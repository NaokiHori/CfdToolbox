#include <assert.h>
#include <stdio.h>
#include "derivatives.h"
#include "memory.h"
#include "parameter.h"

static double compute_wavenumber(
    const size_t nx,
    const size_t i
) {
  return i < nx / 2 + 1 ? (double)i : (double)i - (double)nx;
}

double compute_angular_wavenumber(
    const size_t nx,
    const double x_length,
    const size_t i
) {
  return 2. * PI / x_length * compute_wavenumber(nx, i);
}

int differentiate_in_x(
    const double x_length,
    const size_t * const nitems,
    const double * const original,
    double * const differentiated
) {
  assert(0 == nitems[0] % 2);
  for (size_t j = 0; j < nitems[1]; j++) {
    differentiated[0 * nitems[1] + j] = 0.;
    differentiated[(nitems[0] / 2) * nitems[1] + j] = 0.;
  }
#pragma omp parallel for
  for (size_t i = 1; i < nitems[0] / 2; i++) {
    const double angular_wavenumber = compute_angular_wavenumber(nitems[0], x_length, i);
    for (size_t j = 0; j < nitems[1]; j++) {
      const size_t indices[2] = {
        i * nitems[1] + j,
        (nitems[0] - i) * nitems[1] + j,
      };
      const double values[2] = {
        original[indices[0]],
        original[indices[1]],
      };
      differentiated[indices[0]] = + angular_wavenumber * values[1];
      differentiated[indices[1]] = - angular_wavenumber * values[0];
    }
  }
  return 0;
}

int temperature_derivatives_initialize(
    const size_t spec_nitems[NDIMS],
    const size_t phys_nitems[NDIMS],
    temperature_derivatives_t * const derivatives
) {
  const size_t spec_size = spec_nitems[0] * spec_nitems[1];
  const size_t phys_size = phys_nitems[0] * phys_nitems[1];
  derivatives->spec_x_derivative = memory_alloc(spec_size, sizeof(double));
  derivatives->phys_x_derivative = memory_alloc(phys_size, sizeof(double));
  derivatives->phys_y_derivative = memory_alloc(phys_size, sizeof(double));
  return 0;
}

int temperature_derivatives_finalize(
    temperature_derivatives_t * const derivatives
) {
  memory_free(derivatives->spec_x_derivative);
  memory_free(derivatives->phys_x_derivative);
  memory_free(derivatives->phys_y_derivative);
  return 0;
}

int streamfunction_derivatives_initialize(
    const size_t spec_nitems[NDIMS],
    const size_t phys_nitems[NDIMS],
    streamfunction_derivatives_t * const derivatives
) {
  const size_t spec_size = spec_nitems[0] * spec_nitems[1];
  const size_t phys_size = phys_nitems[0] * phys_nitems[1];
  derivatives->spec_x_derivative = memory_alloc(spec_size, sizeof(double));
  derivatives->spec_x_derivative_2 = memory_alloc(spec_size, sizeof(double));
  derivatives->spec_x_derivative_3 = memory_alloc(spec_size, sizeof(double));
  derivatives->phys_x_derivative = memory_alloc(phys_size, sizeof(double));
  derivatives->phys_x_derivative_3 = memory_alloc(phys_size, sizeof(double));
  derivatives->phys_y_derivative = memory_alloc(phys_size, sizeof(double));
  derivatives->phys_y_derivative_3 = memory_alloc(phys_size, sizeof(double));
  derivatives->phys_x_derivative_y_derivative_2 = memory_alloc(phys_size, sizeof(double));
  derivatives->phys_x_derivative_2_y_derivative = memory_alloc(phys_size, sizeof(double));
  return 0;
}

int streamfunction_derivatives_finalize(
    streamfunction_derivatives_t * const derivatives
) {
  memory_free(derivatives->spec_x_derivative);
  memory_free(derivatives->spec_x_derivative_2);
  memory_free(derivatives->spec_x_derivative_3);
  memory_free(derivatives->phys_x_derivative);
  memory_free(derivatives->phys_x_derivative_3);
  memory_free(derivatives->phys_y_derivative);
  memory_free(derivatives->phys_y_derivative_3);
  memory_free(derivatives->phys_x_derivative_y_derivative_2);
  memory_free(derivatives->phys_x_derivative_2_y_derivative);
  return 0;
}

int temperature_compute_derivatives(
    transform_t * const transform,
    const double x_length,
    const legendre_polynomial_transform_operators_t * const operators,
    const double * const spec_temperature,
    temperature_derivatives_t * const derivatives
) {
  size_t spec_nitems[NDIMS] = {0};
  transform_get_spec_nitems(transform, spec_nitems);
  // x derivative
  differentiate_in_x(
      x_length,
      spec_nitems,
      spec_temperature,
      derivatives->spec_x_derivative
  );
  transform_backward(
      transform,
      operators->backward,
      derivatives->spec_x_derivative,
      derivatives->phys_x_derivative
  );
  // y derivative
  transform_backward(
      transform,
      operators->derivative,
      spec_temperature,
      derivatives->phys_y_derivative
  );
  return 0;
}

int streamfunction_compute_derivatives(
    transform_t * const transform,
    const double x_length,
    const legendre_polynomial_transform_operators_t * const operators,
    const double * const spec_streamfunction,
    streamfunction_derivatives_t * const derivatives
) {
  size_t spec_nitems[NDIMS] = {0};
  transform_get_spec_nitems(transform, spec_nitems);
  // x derivatives
  differentiate_in_x(
      x_length,
      spec_nitems,
      spec_streamfunction,
      derivatives->spec_x_derivative
  );
  transform_backward(
      transform,
      operators->backward,
      derivatives->spec_x_derivative,
      derivatives->phys_x_derivative
  );
  differentiate_in_x(
      x_length,
      spec_nitems,
      derivatives->spec_x_derivative,
      derivatives->spec_x_derivative_2
  );
  differentiate_in_x(
      x_length,
      spec_nitems,
      derivatives->spec_x_derivative_2,
      derivatives->spec_x_derivative_3
  );
  transform_backward(
      transform,
      operators->backward,
      derivatives->spec_x_derivative_3,
      derivatives->phys_x_derivative_3
  );
  // y derivatives
  transform_backward(
      transform,
      operators->derivative,
      spec_streamfunction,
      derivatives->phys_y_derivative
  );
  transform_backward(
      transform,
      operators->derivative_3,
      spec_streamfunction,
      derivatives->phys_y_derivative_3
  );
  // mixed derivatives
  transform_backward(
      transform,
      operators->derivative_2,
      derivatives->spec_x_derivative,
      derivatives->phys_x_derivative_y_derivative_2
  );
  transform_backward(
      transform,
      operators->derivative,
      derivatives->spec_x_derivative_2,
      derivatives->phys_x_derivative_2_y_derivative
  );
  return 0;
}

