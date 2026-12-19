#include <errno.h>
#include <math.h>
#include <stdio.h>
#include "derivatives.h"
#include "legendre_polynomial.h"
#include "memory.h"
#include "parameter.h"
#include "./monitor.h"

#define LOG_DIRECTORY "output/log/"
#define HEAT_FLUX_FILE_NAME LOG_DIRECTORY "heat_flux.dat"
#define HEAT_FLUX_VOLUME_FILE_NAME LOG_DIRECTORY "heat_flux_volume.dat"
#define KINETIC_DISSIPATION_FILE_NAME LOG_DIRECTORY "kinetic_dissipation.dat"
#define THERMAL_DISSIPATION_FILE_NAME LOG_DIRECTORY "thermal_dissipation.dat"

static int initialize_file(
    const char file_name[]
) {
  errno = 0;
  FILE * const fp = fopen(file_name, "w");
  if (NULL == fp) {
    perror(file_name);
    return 1;
  }
  fclose(fp);
  return 0;
}

int monitor_initialize(
    void
) {
  initialize_file(HEAT_FLUX_FILE_NAME);
  initialize_file(HEAT_FLUX_VOLUME_FILE_NAME);
  initialize_file(THERMAL_DISSIPATION_FILE_NAME);
  initialize_file(KINETIC_DISSIPATION_FILE_NAME);
  return 0;
}

static int output(
    const char file_name[],
    const size_t step,
    const double time,
    const size_t nitems,
    const double * const items
) {
  if (NULL == items) {
    return 1;
  }
  errno = 0;
  FILE * const fp = fopen(file_name, "a");
  if (NULL == fp) {
    perror(file_name);
    return 1;
  }
  fprintf(
      fp,
      "%zu % .15e ",
      step,
      time
  );
  for (size_t n = 0; n < nitems; n++) {
    fprintf(fp, "% .15e%c", items[n], nitems - 1 == n ? '\n' : ' ');
  }
  fclose(fp);
  return 0;
}

static int monitor_heat_flux_on_the_walls(
    const size_t step,
    const double time,
    const double x_length,
    const double temperature_diffusivity,
    transform_t * const transform,
    const double * const spec_temperature
) {
  size_t spec_nitems[NDIMS] = {0};
  size_t phys_nitems[NDIMS] = {0};
  transform_get_spec_nitems(transform, spec_nitems);
  transform_get_phys_nitems(transform, phys_nitems);
  // heat flux integrated on the walls
  double gradients[2] = {0., 0.};
  for (size_t j = 0; j < spec_nitems[1]; j++) {
    size_t k = 0;
    if (0 != legendre_polynomial_to_wavenumber(spec_nitems[1], j, &k)) {
      return 1;
    }
    // only zero-th mode in x contributes
    const double value = spec_temperature[0 * spec_nitems[1] + j];
    const double factor = 2. * k + 3.;
    gradients[0] += value * factor * (0 == k % 2 ? + 1. : - 1.);
    gradients[1] -= value * factor;
  }
  double heat_fluxes[2] = {0., 0.};
  for (size_t n = 0; n < 2; n++) {
    heat_fluxes[n] = - temperature_diffusivity * x_length * (
        + 0.5 * TEMPERATURE_DIFFERENCE
        + gradients[n] / phys_nitems[0]
    );
  }
  output(HEAT_FLUX_FILE_NAME, step, time, 2, heat_fluxes);
  return 0;
}

static int monitor_heat_flux_in_the_volume(
    const size_t step,
    const double time,
    const double x_length,
    const double temperature_diffusivity,
    transform_t * const transform,
    const legendre_polynomial_t * const legendre_polynomial,
    const legendre_polynomial_transform_operators_t * const temperature_operators,
    const legendre_polynomial_transform_operators_t * const streamfunction_operators,
    const double * const spec_temperature,
    const double * const spec_streamfunction
) {
  size_t spec_nitems[NDIMS] = {0};
  size_t phys_nitems[NDIMS] = {0};
  transform_get_spec_nitems(transform, spec_nitems);
  transform_get_phys_nitems(transform, phys_nitems);
  double * const phys_temperature = memory_alloc(phys_nitems[0] * phys_nitems[1], sizeof(double));
  double * const streamfunction_x_derivative = memory_alloc(phys_nitems[0] * phys_nitems[1], sizeof(double));
  // temperature
  transform_backward(
      transform,
      temperature_operators->backward,
      spec_temperature,
      phys_temperature
  );
  // x-differentiated streamfunction
  differentiate_in_x(
      x_length,
      spec_nitems,
      spec_streamfunction,
      streamfunction_x_derivative
  );
  transform_backward(
      transform,
      streamfunction_operators->backward,
      streamfunction_x_derivative,
      streamfunction_x_derivative
  );
  // integrate advective contribution
  const double * const weights = legendre_polynomial->weights;
  double advective = 0.;
  for (size_t j = 0; j < phys_nitems[1]; j++) {
    for (size_t i = 0; i < phys_nitems[0]; i++) {
      const size_t index = j * phys_nitems[0] + i;
      advective -= 1. / Y_LENGTH
        * x_length / phys_nitems[0]
        * weights[j]
        * streamfunction_x_derivative[index]
        * phys_temperature[index];
    }
  }
  memory_free(phys_temperature);
  memory_free(streamfunction_x_derivative);
  const double diffusive = - temperature_diffusivity
    * x_length
    * TEMPERATURE_DIFFERENCE / Y_LENGTH;
  const double value = advective + diffusive;
  output(HEAT_FLUX_VOLUME_FILE_NAME, step, time, 1, &value);
  return 0;
}

static int monitor_kinetic_dissipation(
    const size_t step,
    const double time,
    const double x_length,
    const double momentum_diffusivity,
    transform_t * const transform,
    const legendre_polynomial_t * const legendre_polynomial,
    const legendre_polynomial_transform_operators_t * const streamfunction_operators,
    const double * const spec_streamfunction
) {
  size_t spec_nitems[NDIMS] = {0};
  size_t phys_nitems[NDIMS] = {0};
  transform_get_spec_nitems(transform, spec_nitems);
  transform_get_phys_nitems(transform, phys_nitems);
  double * const xx_derivatives = memory_alloc(phys_nitems[0] * phys_nitems[1], sizeof(double));
  double * const xy_derivatives = memory_alloc(phys_nitems[0] * phys_nitems[1], sizeof(double));
  double * const yy_derivatives = memory_alloc(phys_nitems[0] * phys_nitems[1], sizeof(double));
  differentiate_in_x(
      x_length,
      spec_nitems,
      spec_streamfunction,
      xx_derivatives
  );
  transform_backward(
      transform,
      streamfunction_operators->derivative,
      xx_derivatives,
      xy_derivatives
  );
  differentiate_in_x(
      x_length,
      spec_nitems,
      xx_derivatives,
      xx_derivatives
  );
  transform_backward(
      transform,
      streamfunction_operators->backward,
      xx_derivatives,
      xx_derivatives
  );
  transform_backward(
      transform,
      streamfunction_operators->derivative_2,
      spec_streamfunction,
      yy_derivatives
  );
  const double * const weights = legendre_polynomial->weights;
  double value = 0.;
  for (size_t j = 0; j < phys_nitems[1]; j++) {
    for (size_t i = 0; i < phys_nitems[0]; i++) {
      const double xx_derivative = xx_derivatives[j * phys_nitems[0] + i];
      const double xy_derivative = xy_derivatives[j * phys_nitems[0] + i];
      const double yy_derivative = yy_derivatives[j * phys_nitems[0] + i];
      value += momentum_diffusivity
        * x_length / phys_nitems[0]
        * weights[j]
        * (
            + 1. * pow(xx_derivative, 2.)
            + 2. * pow(xy_derivative, 2.)
            + 1. * pow(yy_derivative, 2.)
        );
    }
  }
  memory_free(xx_derivatives);
  memory_free(xy_derivatives);
  memory_free(yy_derivatives);
  output(KINETIC_DISSIPATION_FILE_NAME, step, time, 1, &value);
  return 0;
}

static int monitor_thermal_dissipation(
    const size_t step,
    const double time,
    const double x_length,
    const double temperature_diffusivity,
    transform_t * const transform,
    const legendre_polynomial_t * const legendre_polynomial,
    const legendre_polynomial_transform_operators_t * const temperature_operators,
    const double * const spec_temperature
) {
  size_t spec_nitems[NDIMS] = {0};
  size_t phys_nitems[NDIMS] = {0};
  transform_get_spec_nitems(transform, spec_nitems);
  transform_get_phys_nitems(transform, phys_nitems);
  double * const x_derivatives = memory_alloc(phys_nitems[0] * phys_nitems[1], sizeof(double));
  double * const y_derivatives = memory_alloc(phys_nitems[0] * phys_nitems[1], sizeof(double));
  // compute x derivative
  differentiate_in_x(
      x_length,
      spec_nitems,
      spec_temperature,
      x_derivatives
  );
  transform_backward(
      transform,
      temperature_operators->backward,
      x_derivatives,
      x_derivatives
  );
  // compute y derivative
  transform_backward(
      transform,
      temperature_operators->derivative,
      spec_temperature,
      y_derivatives
  );
  const double * const weights = legendre_polynomial->weights;
  double value = 0.;
  for (size_t j = 0; j < phys_nitems[1]; j++) {
    for (size_t i = 0; i < phys_nitems[0]; i++) {
      const double x_derivative = x_derivatives[j * phys_nitems[0] + i];
      const double y_derivative = y_derivatives[j * phys_nitems[0] + i];
      value += temperature_diffusivity
        * x_length / phys_nitems[0]
        * weights[j]
        * (
            + pow(x_derivative, 2.)
            + pow(y_derivative, 2.)
            + y_derivative * TEMPERATURE_DIFFERENCE
            + pow(0.5 * TEMPERATURE_DIFFERENCE, 2.)
        );
    }
  }
  memory_free(x_derivatives);
  memory_free(y_derivatives);
  output(THERMAL_DISSIPATION_FILE_NAME, step, time, 1, &value);
  return 0;
}

int monitor(
    const size_t step,
    const double time,
    const double x_length,
    const double temperature_diffusivity,
    const double momentum_diffusivity,
    transform_t * const transform,
    const legendre_polynomial_t * const legendre_polynomial,
    const legendre_polynomial_transform_operators_t * const temperature_operators,
    const legendre_polynomial_transform_operators_t * const streamfunction_operators,
    const double * const spec_temperature,
    const double * const spec_streamfunction
) {
  monitor_heat_flux_on_the_walls(
      step,
      time,
      x_length,
      temperature_diffusivity,
      transform,
      spec_temperature
  );
  monitor_heat_flux_in_the_volume(
      step,
      time,
      x_length,
      temperature_diffusivity,
      transform,
      legendre_polynomial,
      temperature_operators,
      streamfunction_operators,
      spec_temperature,
      spec_streamfunction
  );
  monitor_kinetic_dissipation(
      step,
      time,
      x_length,
      momentum_diffusivity,
      transform,
      legendre_polynomial,
      streamfunction_operators,
      spec_streamfunction
  );
  monitor_thermal_dissipation(
      step,
      time,
      x_length,
      temperature_diffusivity,
      transform,
      legendre_polynomial,
      temperature_operators,
      spec_temperature
  );
  return 0;
}
