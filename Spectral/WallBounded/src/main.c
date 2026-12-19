#include <math.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include "legendre_polynomial.h"
#include "memory.h"
#include "parameter.h"
#include "streamfunction.h"
#include "temperature.h"
#include "transform.h"
#include "./flow_solver.h"
#include "./integrate.h"
#include "./monitor.h"
#include "./save.h"
#include "./scheduler.h"
#include "./visualize.h"

int main(
    void
) {
  const double x_length = 4.;
  // numbers of grid points in the spectral and physical spaces
  // NOTE: physical DOF (M) and spectral DOF (N) should satisfy the following relation
  // 3 * Nx <= 2 * Mx
  // 3 * Ny + 9 <= 2 * My
  const size_t spec_nitems[NDIMS] = {32, 16};
  const size_t phys_nitems[NDIMS] = {48, 29};
  // non-dimensional numbers
  const double Ra = 1.e+4;
  const double Pr = 0.5;
  // duration and frequency
  const double time_max = 5.e+2;
  scheduler_t * monitor_scheduler = NULL;
  scheduler_t * save_scheduler = NULL;
  scheduler_t * visualize_scheduler = NULL;
  if (0 != scheduler_initialize(
      (scheduler_initialize_arguments_t){
        .frequency = 1.e+0,
      },
      &monitor_scheduler
  )) {
    return 1;
  }
  if (0 != scheduler_initialize(
      (scheduler_initialize_arguments_t){
        .frequency = 5.e+1,
      },
      &save_scheduler
  )) {
    return 1;
  }
  if (0 != scheduler_initialize(
      (scheduler_initialize_arguments_t){
        .frequency = 1.e+1,
      },
      &visualize_scheduler
  )) {
    return 1;
  }
  // prepare operators
  double * const xs = memory_alloc(phys_nitems[0], sizeof(double));
  for (size_t i = 0; i < phys_nitems[0]; i++) {
    xs[i] = x_length * i / phys_nitems[0];
  }
  transform_t * transform = NULL;
  if (0 != transform_initialize(spec_nitems, phys_nitems, &transform)) {
    return 1;
  }
  legendre_polynomial_t legendre_polynomial = {0};
  if (0 != legendre_polynomial_initialize(phys_nitems[1], &legendre_polynomial)) {
    return 1;
  }
  temperature_matrices_t temperature_matrices = {0};
  if (0 != temperature_matrices_initialize(
      spec_nitems[1],
      &temperature_matrices
  )) {
    return 1;
  }
  streamfunction_matrices_t streamfunction_matrices = {0};
  if (0 != streamfunction_matrices_initialize(
      spec_nitems[1],
      &streamfunction_matrices
  )) {
    return 1;
  }
  legendre_polynomial_transform_operators_t temperature_legendre_polynomial_transform_operators = {0};
  if (0 != temperature_legendre_polynomial_transform_operators_initialize(
      spec_nitems[1],
      phys_nitems[1],
      &legendre_polynomial,
      &temperature_matrices,
      &temperature_legendre_polynomial_transform_operators
  )) {
    return 1;
  }
  legendre_polynomial_transform_operators_t streamfunction_legendre_polynomial_transform_operators = {0};
  if (0 != streamfunction_legendre_polynomial_transform_operators_initialize(
      spec_nitems[1],
      phys_nitems[1],
      &legendre_polynomial,
      &streamfunction_matrices,
      &streamfunction_legendre_polynomial_transform_operators
  )) {
    return 1;
  }
  flow_solver_t flow_solver = {0};
  if (0 != flow_solver_initialize(spec_nitems, phys_nitems, &flow_solver)) {
    return 1;
  }
  visualizer_t visualizer = {0};
  if (0 != visualizer_initialize(
      &(visualizer_resolution_t){
        .width = 800,
        .height = 400,
      },
      &visualizer
  )) {
    return 1;
  }
  // initialize field in physical space
  double * const phys_temperature = memory_alloc(phys_nitems[0] * phys_nitems[1], sizeof(double));
  double * const phys_streamfunction = memory_alloc(phys_nitems[0] * phys_nitems[1], sizeof(double));
  for (size_t k = 1; k < 16; k++) {
    const double phase = 2. * PI * rand() / RAND_MAX;
    for (size_t j = 0; j < phys_nitems[1]; j++) {
      const double y = legendre_polynomial.roots[j];
      for (size_t i = 0; i < phys_nitems[0]; i++) {
        const double x = xs[i];
        phys_temperature[j * phys_nitems[0] + i] +=
          0.01 / k * TEMPERATURE_DIFFERENCE * sin(2. * PI * k * x / x_length + phase) * (1. - pow(y, 2.));
      }
    }
  }
  for (size_t j = 0; j < phys_nitems[1]; j++) {
    for (size_t i = 0; i < phys_nitems[0]; i++) {
      phys_streamfunction[j * phys_nitems[0] + i] = 0.;
    }
  }
  // project to spectral space
  double * const spec_temperature = memory_alloc(spec_nitems[0] * spec_nitems[1], sizeof(double));
  double * const spec_streamfunction = memory_alloc(spec_nitems[0] * spec_nitems[1], sizeof(double));
  if (0 != transform_forward(
      transform,
      temperature_legendre_polynomial_transform_operators.forward,
      phys_temperature,
      spec_temperature
  )) {
    return 1;
  }
  if (0 != transform_forward(
      transform,
      streamfunction_legendre_polynomial_transform_operators.forward,
      phys_streamfunction,
      spec_streamfunction
  )) {
    return 1;
  }
  const double temperature_diffusivity = sqrt(pow(Y_LENGTH, 3.) * fabs(TEMPERATURE_DIFFERENCE) / Ra / Pr);
  const double momentum_diffusivity = Pr * temperature_diffusivity;
  for (;;) {
    static size_t step = 0;
    static double time = 0.;
    // integrate equations in time by one time step
    double dt = 0.;
    if (0 != integrate(
        x_length,
        temperature_diffusivity,
        momentum_diffusivity,
        transform,
        &legendre_polynomial,
        &temperature_legendre_polynomial_transform_operators,
        &streamfunction_legendre_polynomial_transform_operators,
        &temperature_matrices,
        &streamfunction_matrices,
        &flow_solver,
        spec_temperature,
        spec_streamfunction,
        &dt
    )) {
      return 1;
    }
    step += 1;
    time += dt;
    if (time_max < time) {
      break;
    }
    // post processing
    double monitor_next = INFINITY;
    scheduler_get_next(monitor_scheduler, &monitor_next);
    if (monitor_next < time) {
      static size_t index = 0;
      if (0 == index && 0 != monitor_initialize()) {
        return 1;
      }
      monitor(
          step,
          time,
          x_length,
          temperature_diffusivity,
          momentum_diffusivity,
          transform,
          &legendre_polynomial,
          &temperature_legendre_polynomial_transform_operators,
          &streamfunction_legendre_polynomial_transform_operators,
          spec_temperature,
          spec_streamfunction
      );
      printf("%zu % .4e % .4e\n", step, time, dt);
      index += 1;
      scheduler_update_next(monitor_scheduler);
    }
    double save_next = INFINITY;
    scheduler_get_next(save_scheduler, &save_next);
    if (save_next < time) {
      static size_t index = 0;
      save(index, step, time, &spec_nitems, spec_temperature, spec_streamfunction);
      index += 1;
      scheduler_update_next(save_scheduler);
    }
    double visualize_next = INFINITY;
    scheduler_get_next(visualize_scheduler, &visualize_next);
    if (visualize_next < time) {
      visualize(&visualizer, step, &spec_nitems, &phys_nitems, spec_temperature, spec_streamfunction);
      scheduler_update_next(visualize_scheduler);
    }
  }
  temperature_matrices_finalize(&temperature_matrices);
  streamfunction_matrices_finalize(&streamfunction_matrices);
  temperature_legendre_polynomial_transform_operators_finalize(
      &temperature_legendre_polynomial_transform_operators
  );
  streamfunction_legendre_polynomial_transform_operators_finalize(
      &streamfunction_legendre_polynomial_transform_operators
  );
  memory_free(xs);
  memory_free(phys_temperature);
  memory_free(spec_temperature);
  memory_free(phys_streamfunction);
  memory_free(spec_streamfunction);
  flow_solver_finalize(&flow_solver);
  transform_finalize(&transform);
  legendre_polynomial_finalize(&legendre_polynomial);
  scheduler_finalize(&monitor_scheduler);
  scheduler_finalize(&save_scheduler);
  scheduler_finalize(&visualize_scheduler);
  visualizer_finalize(&visualizer);
  return 0;
}

