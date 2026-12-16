#include "derivatives.h"
#include "parameter.h"
#include "runge_kutta.h"
#include "./integrate.h"
#include "./integrate/integrate_streamfunction.h"
#include "./integrate/integrate_temperature.h"
#include "./time_step.h"

// Crank-Nicolson: 0.5
static const double implicit_parameter = 0.5;
static const double max_time_step_size = 1.e-2;
static const double time_step_size_safety_factor = 0.5;

int integrate(
    const double x_length,
    const double temperature_diffusivity,
    const double momentum_diffusivity,
    transform_t * const transform,
    const legendre_polynomial_t * const legendre_polynomial,
    const legendre_polynomial_transform_operators_t * const temperature_operators,
    const legendre_polynomial_transform_operators_t * const streamfunction_operators,
    const temperature_matrices_t * const temperature_matrices,
    const streamfunction_matrices_t * const streamfunction_matrices,
    flow_solver_t * const flow_solver,
    double * const spec_temperature,
    double * const spec_streamfunction,
    double * const dt
) {
  size_t spec_nitems[NDIMS] = {0};
  size_t phys_nitems[NDIMS] = {0};
  transform_get_spec_nitems(transform, spec_nitems);
  transform_get_phys_nitems(transform, phys_nitems);
  temperature_derivatives_t * const temperature_derivatives = &flow_solver->temperature_derivatives;
  streamfunction_derivatives_t * const streamfunction_derivatives = &flow_solver->streamfunction_derivatives;
  runge_kutta_buffers_t * const temperature_runge_kutta_buffers = &flow_solver->temperature_runge_kutta_buffers;
  runge_kutta_buffers_t * const streamfunction_runge_kutta_buffers = &flow_solver->streamfunction_runge_kutta_buffers;
  for (size_t runge_kutta_step = 0; runge_kutta_step < N_RUNGE_KUTTA_STEPS; runge_kutta_step++) {
    const runge_kutta_coefficient_t * const runge_kutta_coefficient = runge_kutta_coefficients + runge_kutta_step;
    // derivatives in the physical space
    temperature_compute_derivatives(
        transform,
        x_length,
        temperature_operators,
        spec_temperature,
        temperature_derivatives
    );
    streamfunction_compute_derivatives(
        transform,
        x_length,
        streamfunction_operators,
        spec_streamfunction,
        streamfunction_derivatives
    );
    if (0 == runge_kutta_step) {
      // ux = d psi / dy
      // uy = - d psi / dx
      compute_time_step_size(
          x_length,
          phys_nitems,
          legendre_polynomial->roots,
          streamfunction_derivatives->phys_y_derivative,
          streamfunction_derivatives->phys_x_derivative,
          max_time_step_size,
          time_step_size_safety_factor,
          dt
      );
    }
    // advective terms
    temperature_compute_advective_term(
        transform,
        temperature_operators,
        streamfunction_derivatives->phys_x_derivative,
        streamfunction_derivatives->phys_y_derivative,
        temperature_derivatives->phys_x_derivative,
        temperature_derivatives->phys_y_derivative,
        flow_solver->phys_temperature_advective,
        flow_solver->spec_temperature_advective
    );
    streamfunction_compute_advective_term(
        transform,
        streamfunction_operators,
        streamfunction_derivatives->phys_x_derivative,
        streamfunction_derivatives->phys_y_derivative,
        streamfunction_derivatives->phys_x_derivative_3,
        streamfunction_derivatives->phys_y_derivative_3,
        streamfunction_derivatives->phys_x_derivative_y_derivative_2,
        streamfunction_derivatives->phys_x_derivative_2_y_derivative,
        flow_solver->phys_streamfunction_advective,
        flow_solver->spec_streamfunction_advective
    );
    // coupling terms
    streamfunction_compute_shift(
        x_length,
        spec_nitems,
        streamfunction_matrices,
        spec_streamfunction,
        flow_solver->spec_shifted
    );
    temperature_compute_buoyancy(
        x_length,
        spec_nitems,
        temperature_matrices,
        spec_temperature,
        flow_solver->spec_buoyancy
    );
    // right-hand-side terms
    temperature_compute_right_hand_side(
        x_length,
        spec_nitems,
        temperature_diffusivity,
        temperature_matrices,
        spec_temperature,
        flow_solver->spec_temperature_advective,
        flow_solver->spec_shifted,
        temperature_runge_kutta_buffers
    );
    streamfunction_compute_right_hand_side(
        x_length,
        spec_nitems,
        momentum_diffusivity,
        streamfunction_matrices,
        spec_streamfunction,
        flow_solver->spec_streamfunction_advective,
        flow_solver->spec_buoyancy,
        streamfunction_runge_kutta_buffers
    );
    // update fields
    temperature_update(
        x_length,
        spec_nitems,
        runge_kutta_coefficient,
        *dt,
        implicit_parameter,
        temperature_diffusivity,
        temperature_matrices,
        flow_solver->temperature_implicit_nsystems,
        flow_solver->temperature_implicit_systems,
        temperature_runge_kutta_buffers,
        spec_temperature
    );
    streamfunction_update(
        x_length,
        spec_nitems,
        runge_kutta_coefficient,
        *dt,
        implicit_parameter,
        momentum_diffusivity,
        streamfunction_matrices,
        flow_solver->streamfunction_implicit_nsystems,
        flow_solver->streamfunction_implicit_systems,
        streamfunction_runge_kutta_buffers,
        spec_streamfunction
    );
  }
  return 0;
}

