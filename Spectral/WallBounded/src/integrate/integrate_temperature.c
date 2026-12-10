#include <math.h>
#include "derivatives.h"
#include "legendre_polynomial.h"
#include "runge_kutta.h"
#include "temperature.h"
#include "tridiagonal.h"
#include "./integrate_temperature.h"

int temperature_compute_advective_term(
    transform_t * const transform,
    const legendre_polynomial_transform_operators_t * const operators,
    const double * const phys_streamfunction_x_derivative,
    const double * const phys_streamfunction_y_derivative,
    const double * const phys_temperature_x_derivative,
    const double * const phys_temperature_y_derivative,
    double * const phys_advective,
    double * const spec_advective
) {
  size_t phys_nitems[NDIMS] = {0};
  transform_get_phys_nitems(transform, phys_nitems);
#pragma omp parallel for
  for (size_t n = 0; n < phys_nitems[0] * phys_nitems[1]; n++) {
    phys_advective[n] =
      - phys_streamfunction_y_derivative[n] * phys_temperature_x_derivative[n]
      + phys_streamfunction_x_derivative[n] * phys_temperature_y_derivative[n];
  }
  transform_forward(
      transform,
      operators->forward_weak,
      phys_advective,
      spec_advective
  );
  return 0;
}

int temperature_compute_buoyancy(
    const double x_length,
    const size_t spec_nitems[NDIMS],
    const temperature_matrices_t * const temperature_matrices,
    const double * const spec_temperature,
    double * const spec_buoyancy
) {
  const size_t spec_nitems_per_parity = spec_nitems[1] / PARITY;
#pragma omp parallel for
  for (size_t i = 0; i < spec_nitems[0]; i++) {
    for (size_t parity = 0; parity < PARITY; parity++) {
      const pentadiagonal_t * const mixed_mass_matrix = temperature_matrices->mixed_mass + parity;
      const double * const inner_lower_diagonals = mixed_mass_matrix->inner_lower_diagonals;
      const double * const main_diagonals = mixed_mass_matrix->main_diagonals;
      const double * const inner_upper_diagonals = mixed_mass_matrix->inner_upper_diagonals;
      const double * const outer_upper_diagonals = mixed_mass_matrix->outer_upper_diagonals;
      for (size_t j = 0; j < spec_nitems_per_parity; j++) {
        const size_t index = i * spec_nitems[1] + j + spec_nitems_per_parity * parity;
        const double * const local_spec_temperature = spec_temperature + index;
        double * const local_spec_buoyancy = spec_buoyancy + index;
        const double inner_lower_diagonal_value = j < 1
          ? 0.
          : *(local_spec_temperature - 1);
        const double main_diagonal_value = *local_spec_temperature;
        const double inner_upper_diagonal_value = spec_nitems_per_parity - 2 < j
          ? 0.
          : *(local_spec_temperature + 1);
        const double outer_upper_diagonal_value = spec_nitems_per_parity - 3 < j
          ? 0.
          : *(local_spec_temperature + 2);
        *local_spec_buoyancy = - (
            + inner_lower_diagonals[j] * inner_lower_diagonal_value
            + main_diagonals[j] * main_diagonal_value
            + inner_upper_diagonals[j] * inner_upper_diagonal_value
            + outer_upper_diagonals[j] * outer_upper_diagonal_value
        );
      }
    }
  }
  differentiate_in_x(x_length, spec_nitems, spec_buoyancy, spec_buoyancy);
  return 0;
}

int temperature_compute_right_hand_side(
    const double x_length,
    const size_t spec_nitems[NDIMS],
    const double diffusivity,
    const temperature_matrices_t * const temperature_matrices,
    const double * const spec_temperature,
    const double * const spec_advective,
    const double * const spec_shifted,
    runge_kutta_buffers_t * const runge_kutta_buffers
) {
  const size_t spec_nitems_per_parity = spec_nitems[1] / PARITY;
#pragma omp parallel for
  for (size_t i = 0; i < spec_nitems[0]; i++) {
    const double angular_wavenumber = compute_angular_wavenumber(spec_nitems[0], x_length, i);
    for (size_t parity = 0; parity < PARITY; parity++) {
      const tridiagonal_t * const mass_matrix = temperature_matrices->mass + parity;
      const double * const stiffness_matrix = temperature_matrices->stiffness[parity];
      for (size_t j = 0; j < spec_nitems_per_parity; j++) {
        const size_t index = i * spec_nitems[1] + j + spec_nitems_per_parity * parity;
        const double * const local_spec_temperature_advective = spec_advective + index;
        const double * const local_spec_shifted = spec_shifted + index;
        const double * const local_spec_temperature = spec_temperature + index;
        double * const local_temperature_explicit_previous =
          runge_kutta_buffers->explicit_previous + index;
        double * const local_temperature_explicit_current =
          runge_kutta_buffers->explicit_current + index;
        double * const local_temperature_implicit =
          runge_kutta_buffers->implicit + index;
        const double lower_diagonal_value = j < 1
          ? 0.
          : *(local_spec_temperature - 1);
        const double main_diagonal_value = *local_spec_temperature;
        const double upper_diagonal_value = spec_nitems_per_parity - 2 < j
          ? 0.
          : *(local_spec_temperature + 1);
        *local_temperature_explicit_previous = *local_temperature_explicit_current;
        *local_temperature_explicit_current =
          // advection
          + *local_spec_temperature_advective
          // buoyancy
          + *local_spec_shifted;
        *local_temperature_implicit =
          // diffusion in x
          - diffusivity * pow(angular_wavenumber, 2.) * (
              + mass_matrix->lower_diagonals[j] * lower_diagonal_value
              + mass_matrix->main_diagonals[j] * main_diagonal_value
              + mass_matrix->upper_diagonals[j] * upper_diagonal_value
          )
          // diffusion in y
          + diffusivity * stiffness_matrix[j] * main_diagonal_value;
      }
    }
  }
  return 0;
}

static int invert_matrix(
    const size_t nitems,
    const temperature_matrices_t * const matrices,
    const double diffusion_factor,
    const double angular_wavenumber,
    double * const inouts
) {
  if (0 != nitems % PARITY) {
    return 1;
  }
  const size_t nitems_per_parity = nitems / PARITY;
  const double coefficient_mass =
    + 1.
    + diffusion_factor * pow(angular_wavenumber, 2.);
  const double coefficient_stiffness =
    - diffusion_factor;
  // solve two (even/odd) tridiagonal systems
  tridiagonal_solver_t * const implicit_solver = matrices->implicit_solver;
  double * lower_diagonals = NULL;
  double * main_diagonals = NULL;
  double * upper_diagonals = NULL;
  if (0 != tridiagonal_solver_get_diagonals(
      implicit_solver,
      &lower_diagonals,
      &main_diagonals,
      &upper_diagonals
  )) {
    return 1;
  }
  for (size_t parity = 0; parity < PARITY; parity++) {
    const tridiagonal_t * const mass_matrix = matrices->mass + parity;
    const double * const stiffness_matrix = matrices->stiffness[parity];
    for (size_t i = 0; i < nitems_per_parity; i++) {
      lower_diagonals[i] = coefficient_mass * mass_matrix->lower_diagonals[i];
      main_diagonals[i] =
        + coefficient_mass * mass_matrix->main_diagonals[i]
        + coefficient_stiffness * stiffness_matrix[i];
      upper_diagonals[i] = coefficient_mass * mass_matrix->upper_diagonals[i];
    }
    tridiagonal_solver_set(implicit_solver);
    tridiagonal_solver_solve(implicit_solver, inouts + nitems_per_parity * parity);
  }
  return 0;
}

int temperature_update(
    const double x_length,
    const size_t spec_nitems[NDIMS],
    const runge_kutta_coefficient_t * const runge_kutta_coefficient,
    const double dt,
    const double implicit_parameter,
    const double diffusivity,
    const temperature_matrices_t * const temperature_matrices,
    runge_kutta_buffers_t * const runge_kutta_buffers,
    double * const spec_temperature
) {
  runge_kutta_update(
      runge_kutta_coefficient,
      dt,
      runge_kutta_buffers
  );
  double * const increment = runge_kutta_buffers->increment;
  // TODO: parallelize
  for (size_t i = 0; i < spec_nitems[0]; i++) {
    invert_matrix(
        spec_nitems[1],
        temperature_matrices,
        runge_kutta_coefficient->implicit * implicit_parameter * dt * diffusivity,
        compute_angular_wavenumber(spec_nitems[0], x_length, i),
        increment + i * spec_nitems[1]
    );
  }
  for (size_t n = 0; n < spec_nitems[0] * spec_nitems[1]; n++) {
    spec_temperature[n] += increment[n];
  }
  return 0;
}

