#include <math.h>
#include "./time_step.h"

int compute_time_step_size(
    const double x_length,
    const size_t phys_nitems[2],
    const double * const ys,
    const double * const ux,
    const double * const uy,
    const double max_time_step_size,
    const double safety_factor,
    double * const time_step_size
) {
  double dt = max_time_step_size;
  const double dx = x_length / phys_nitems[0];
  for (size_t j = 0; j < phys_nitems[1]; j++) {
    double dy = 1.;
    if (0 < j) {
      dy = fmin(dy, ys[j] - ys[j - 1]);
    }
    if (j < phys_nitems[1] - 1) {
      dy = fmin(dy, ys[j + 1] - ys[j]);
    }
    for (size_t i = 0; i < phys_nitems[0]; i++) {
      const size_t index = j * phys_nitems[0] + i;
      dt = fmin(dt, dx / fmax(1.e-8, fabs(ux[index])));
      dt = fmin(dt, dy / fmax(1.e-8, fabs(uy[index])));
    }
  }
  *time_step_size = dt * safety_factor;
  return 0;
}

