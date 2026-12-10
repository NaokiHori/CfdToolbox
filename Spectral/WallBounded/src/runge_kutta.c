#include "memory.h"
#include "runge_kutta.h"

const runge_kutta_coefficient_t runge_kutta_coefficients[N_RUNGE_KUTTA_STEPS] = {
  {
    .explicit_current = 32. / 60.,
    .explicit_previous = 0. / 60.,
    .implicit = 32. / 60.,
  },
  {
    .explicit_current = 25. / 60.,
    .explicit_previous = - 17. / 60.,
    .implicit = 8. / 60.,
  },
  {
    .explicit_current = 45. / 60.,
    .explicit_previous = - 25. / 60.,
    .implicit = 20. / 60.,
  },
};

int runge_kutta_initialize_buffers(
    const size_t nitems,
    runge_kutta_buffers_t * const buffers
) {
  buffers->nitems = nitems;
  buffers->explicit_current = memory_alloc(nitems, sizeof(double));
  buffers->explicit_previous = memory_alloc(nitems, sizeof(double));
  buffers->implicit = memory_alloc(nitems, sizeof(double));
  buffers->increment = memory_alloc(nitems, sizeof(double));
  for (size_t n = 0; n < nitems; n++) {
    buffers->explicit_previous[n] = 0.;
  }
  return 0;
}

int runge_kutta_finalize_buffers(
    runge_kutta_buffers_t * const buffers
) {
  memory_free(buffers->explicit_current);
  memory_free(buffers->explicit_previous);
  memory_free(buffers->implicit);
  memory_free(buffers->increment);
  return 0;
}

int runge_kutta_update(
    const runge_kutta_coefficient_t * const runge_kutta_coefficient,
    const double dt,
    runge_kutta_buffers_t * const buffers
) {
  const size_t nitems = buffers->nitems;
  const double * const explicit_current = buffers->explicit_current;
  const double * const explicit_previous = buffers->explicit_previous;
  const double * const implicit = buffers->implicit;
  double * const increment = buffers->increment;
  for (size_t n = 0; n < nitems; n++) {
    increment[n] = dt * (
        + runge_kutta_coefficient->explicit_current * explicit_current[n]
        + runge_kutta_coefficient->explicit_previous * explicit_previous[n]
        + runge_kutta_coefficient->implicit * implicit[n]
    );
  }
  return 0;
}

