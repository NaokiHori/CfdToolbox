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

int log_output(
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
  // temperature derivative at the walls, averaged in x (shifted temperature)
  // only the x-averaged mode (i = 0) contributes
  // Q_k = P_k - P_{k+2} satisfies
  //   Q_k'(+1) = - (2 k + 3)
  //   Q_k'(-1) = (-1)^k (2 k + 3)
  // spectral values are scaled by the number of points in x
  double gradients[2] = {0., 0.};
  for (size_t j = 0; j < spec_nitems[1]; j++) {
    size_t k = 0;
    if (0 != legendre_polynomial_to_wavenumber(spec_nitems[1], j, &k)) {
      return 1;
    }
    const double value = spec_temperature[0 * spec_nitems[1] + j] / phys_nitems[0];
    const double factor = 2. * k + 3.;
    gradients[0] += value * (0 == k % 2 ? + factor : - factor);
    gradients[1] += value * (- factor);
  }
  double heat_fluxes[2] = {0., 0.};
  for (size_t n = 0; n < 2; n++) {
    heat_fluxes[n] = - temperature_diffusivity * (gradients[n] + 0.5 * TEMPERATURE_DIFFERENCE) * x_length;
  }
  errno = 0;
  FILE * const fp = fopen(HEAT_FLUX_FILE_NAME, "a");
  if (NULL == fp) {
    perror(HEAT_FLUX_FILE_NAME);
    return 1;
  }
  fprintf(
      fp,
      "%zu % .15e % .15e % .15e\n",
      step,
      time,
      heat_fluxes[0],
      heat_fluxes[1]
  );
  fclose(fp);
  return 0;
}
