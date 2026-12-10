#if !defined(RUNGE_KUTTA_H)
#define RUNGE_KUTTA_H

#include <stddef.h>

#define N_RUNGE_KUTTA_STEPS 3

typedef struct {
  double explicit_current;
  double explicit_previous;
  double implicit;
} runge_kutta_coefficient_t;

extern const runge_kutta_coefficient_t runge_kutta_coefficients[N_RUNGE_KUTTA_STEPS];

typedef struct {
  size_t nitems;
  double * explicit_current;
  double * explicit_previous;
  double * implicit;
  double * increment;
} runge_kutta_buffers_t;

extern int runge_kutta_initialize_buffers(
    const size_t nitems,
    runge_kutta_buffers_t * const buffers
);

extern int runge_kutta_finalize_buffers(
    runge_kutta_buffers_t * const buffers
);

extern int runge_kutta_update(
    const runge_kutta_coefficient_t * const runge_kutta_coefficient,
    const double dt,
    runge_kutta_buffers_t * const buffers
);

#endif // RUNGE_KUTTA_H
