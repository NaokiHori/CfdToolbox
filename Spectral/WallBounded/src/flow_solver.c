#include "memory.h"
#include "./flow_solver.h"

int flow_solver_initialize(
    const size_t spec_nitems[NDIMS],
    const size_t phys_nitems[NDIMS],
    flow_solver_t * const flow_solver
) {
  const size_t spec_size = spec_nitems[0] * spec_nitems[1];
  const size_t phys_size = phys_nitems[0] * phys_nitems[1];
  if (0 != temperature_derivatives_initialize(
      spec_nitems,
      phys_nitems,
      &flow_solver->temperature_derivatives
  )) {
    return 1;
  }
  if (0 != streamfunction_derivatives_initialize(
      spec_nitems,
      phys_nitems,
      &flow_solver->streamfunction_derivatives
  )) {
    return 1;
  }
  flow_solver->phys_temperature_advective = memory_alloc(phys_size, sizeof(double));
  flow_solver->spec_temperature_advective = memory_alloc(spec_size, sizeof(double));
  flow_solver->phys_streamfunction_advective = memory_alloc(phys_size, sizeof(double));
  flow_solver->spec_streamfunction_advective = memory_alloc(spec_size, sizeof(double));
  flow_solver->spec_shifted = memory_alloc(spec_size, sizeof(double));
  flow_solver->spec_buoyancy = memory_alloc(spec_size, sizeof(double));
  if (0 != runge_kutta_initialize_buffers(spec_size, &flow_solver->temperature_runge_kutta_buffers)) {
    return 1;
  }
  if (0 != runge_kutta_initialize_buffers(spec_size, &flow_solver->streamfunction_runge_kutta_buffers)) {
    return 1;
  }
  if (0 != spec_nitems[1] % PARITY) {
    return 1;
  }
  flow_solver->temperature_implicit_nsystems = spec_nitems[0] * PARITY;
  flow_solver->temperature_implicit_systems = memory_alloc(flow_solver->temperature_implicit_nsystems, sizeof(tridiagonal_t));
  for (size_t n = 0; n < flow_solver->temperature_implicit_nsystems; n++) {
    if (0 != tridiagonal_initialize(
        spec_nitems[1] / PARITY,
        flow_solver->temperature_implicit_systems + n
    )) {
      return 1;
    }
  }
  flow_solver->streamfunction_implicit_nsystems = spec_nitems[0] * PARITY;
  flow_solver->streamfunction_implicit_systems = memory_alloc(flow_solver->streamfunction_implicit_nsystems, sizeof(pentadiagonal_t));
  for (size_t n = 0; n < flow_solver->streamfunction_implicit_nsystems; n++) {
    if (0 != pentadiagonal_initialize(
        spec_nitems[1] / PARITY,
        flow_solver->streamfunction_implicit_systems + n
    )) {
      return 1;
    }
  }
  return 0;
}

int flow_solver_finalize(
    flow_solver_t * const flow_solver
) {
  temperature_derivatives_finalize(&flow_solver->temperature_derivatives);
  streamfunction_derivatives_finalize(&flow_solver->streamfunction_derivatives);
  memory_free(flow_solver->phys_temperature_advective);
  memory_free(flow_solver->spec_temperature_advective);
  memory_free(flow_solver->phys_streamfunction_advective);
  memory_free(flow_solver->spec_streamfunction_advective);
  memory_free(flow_solver->spec_shifted);
  memory_free(flow_solver->spec_buoyancy);
  runge_kutta_finalize_buffers(&flow_solver->temperature_runge_kutta_buffers);
  runge_kutta_finalize_buffers(&flow_solver->streamfunction_runge_kutta_buffers);
  for (size_t n = 0; n < flow_solver->temperature_implicit_nsystems; n++) {
    tridiagonal_finalize(flow_solver->temperature_implicit_systems + n);
  }
  memory_free(flow_solver->temperature_implicit_systems);
  for (size_t n = 0; n < flow_solver->streamfunction_implicit_nsystems; n++) {
    pentadiagonal_finalize(flow_solver->streamfunction_implicit_systems + n);
  }
  memory_free(flow_solver->streamfunction_implicit_systems);
  return 0;
}
