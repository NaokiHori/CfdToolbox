#if !defined(FLOW_SOLVER_H)
#define FLOW_SOLVER_H

#include <stddef.h>
#include "derivatives.h"
#include "runge_kutta.h"
#include "transform.h"

typedef struct {
  // derivatives in the physical space
  temperature_derivatives_t temperature_derivatives;
  streamfunction_derivatives_t streamfunction_derivatives;
  // advective terms
  double * phys_temperature_advective;
  double * spec_temperature_advective;
  double * phys_streamfunction_advective;
  double * spec_streamfunction_advective;
  // coupling terms
  double * spec_shifted;
  double * spec_buoyancy;
  // time integration
  runge_kutta_buffers_t temperature_runge_kutta_buffers;
  runge_kutta_buffers_t streamfunction_runge_kutta_buffers;
} flow_solver_t;

extern int flow_solver_initialize(
    const size_t spec_nitems[NDIMS],
    const size_t phys_nitems[NDIMS],
    flow_solver_t * const flow_solver
);

extern int flow_solver_finalize(
    flow_solver_t * const flow_solver
);

#endif // FLOW_SOLVER_H
