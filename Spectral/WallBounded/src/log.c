#include <errno.h>
#include <stdio.h>
#include "legendre_polynomial.h"
#include "parameter.h"
#include "./log.h"

#define LOG_DIRECTORY "output/log/"
#define HEAT_FLUX_FILE_NAME LOG_DIRECTORY "heat_flux.dat"

int log_initialize(
    void
) {
  errno = 0;
  FILE * const fp = fopen(HEAT_FLUX_FILE_NAME, "w");
  if (NULL == fp) {
    perror(HEAT_FLUX_FILE_NAME);
    return 1;
  }
  fclose(fp);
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

static int log_heat_flux_on_the_walls(
    const size_t step,
    const double time,
    const double x_length,
    const double temperature_diffusivity,
    const transform_t * const transform,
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

int log_output(
    const size_t step,
    const double time,
    const double x_length,
    const double temperature_diffusivity,
    const transform_t * const transform,
    const double * const spec_temperature
) {
  log_heat_flux_on_the_walls(step, time, x_length, temperature_diffusivity, transform, spec_temperature);
  return 0;
}
