#include <math.h>
#include "derivatives.h"
#include "legendre_polynomial.h"
#include "parameter.h"
#include "pentadiagonal.h"
#include "runge_kutta.h"
#include "streamfunction.h"
#include "tridiagonal.h"
#include "./integrate_streamfunction.h"

int streamfunction_compute_advective_term(
    transform_t * const transform,
    const legendre_polynomial_transform_operators_t * const operators,
    const double * const phys_streamfunction_x_derivative,
    const double * const phys_streamfunction_y_derivative,
    const double * const phys_streamfunction_x_derivative_3,
    const double * const phys_streamfunction_y_derivative_3,
    const double * const phys_streamfunction_x_derivative_y_derivative_2,
    const double * const phys_streamfunction_x_derivative_2_y_derivative,
    double * const phys_advective,
    double * const spec_advective
) {
  size_t phys_nitems[NDIMS] = {0};
  transform_get_phys_nitems(transform, phys_nitems);
#pragma omp parallel for
  for (size_t n = 0; n < phys_nitems[0] * phys_nitems[1]; n++) {
    phys_advective[n] =
      - phys_streamfunction_y_derivative[n] * (
          + phys_streamfunction_x_derivative_3[n]
          + phys_streamfunction_x_derivative_y_derivative_2[n]
      )
      + phys_streamfunction_x_derivative[n] * (
          + phys_streamfunction_x_derivative_2_y_derivative[n]
          + phys_streamfunction_y_derivative_3[n]
      );
  }
  transform_forward(
      transform,
      operators->forward_weak,
      phys_advective,
      spec_advective
  );
  return 0;
}

int streamfunction_compute_shift(
    const double x_length,
    const size_t spec_nitems[NDIMS],
    const streamfunction_matrices_t * const streamfunction_matrices,
    const double * const spec_streamfunction,
    double * const spec_shifted
) {
  const size_t spec_nitems_per_parity = spec_nitems[1] / PARITY;
#pragma omp parallel for
  for (size_t i = 0; i < spec_nitems[0]; i++) {
    for (size_t parity = 0; parity < PARITY; parity++) {
      const pentadiagonal_t * const mixed_mass_matrix = streamfunction_matrices->mixed_mass + parity;
      const double * const outer_lower_diagonals = mixed_mass_matrix->outer_lower_diagonals;
      const double * const inner_lower_diagonals = mixed_mass_matrix->inner_lower_diagonals;
      const double * const main_diagonals = mixed_mass_matrix->main_diagonals;
      const double * const inner_upper_diagonals = mixed_mass_matrix->inner_upper_diagonals;
      for (size_t j = 0; j < spec_nitems_per_parity; j++) {
        const size_t index = i * spec_nitems[1] + j + spec_nitems_per_parity * parity;
        const double * const local_spec_streamfunction = spec_streamfunction + index;
        double * const local_spec_shifted = spec_shifted + index;
        const double outer_lower_diagonal_value = j < 2
          ? 0.
          : *(local_spec_streamfunction - 2);
        const double inner_lower_diagonal_value = j < 1
          ? 0.
          : *(local_spec_streamfunction - 1);
        const double main_diagonal_value = *local_spec_streamfunction;
        const double inner_upper_diagonal_value = spec_nitems_per_parity - 2 < j
          ? 0.
          : *(local_spec_streamfunction + 1);
        *local_spec_shifted = TEMPERATURE_DIFFERENCE / Y_LENGTH * (
            + outer_lower_diagonals[j] * outer_lower_diagonal_value
            + inner_lower_diagonals[j] * inner_lower_diagonal_value
            + main_diagonals[j] * main_diagonal_value
            + inner_upper_diagonals[j] * inner_upper_diagonal_value
        );
      }
    }
  }
  differentiate_in_x(x_length, spec_nitems, spec_shifted, spec_shifted);
  return 0;
}

int streamfunction_compute_right_hand_side(
    const double x_length,
    const size_t spec_nitems[NDIMS],
    const double diffusivity,
    const streamfunction_matrices_t * const streamfunction_matrices,
    const double * const spec_streamfunction,
    const double * const spec_advective,
    const double * const spec_buoyancy,
    runge_kutta_buffers_t * const runge_kutta_buffers
) {
  const size_t spec_nitems_per_parity = spec_nitems[1] / PARITY;
#pragma omp parallel for
  for (size_t i = 0; i < spec_nitems[0]; i++) {
    const double angular_wavenumber = compute_angular_wavenumber(spec_nitems[0], x_length, i);
    for (size_t parity = 0; parity < PARITY; parity++) {
      const pentadiagonal_t * const mass_matrix = streamfunction_matrices->mass + parity;
      const tridiagonal_t * const stiffness_matrix = streamfunction_matrices->stiffness + parity;
      const double * const biharmonic_matrix = streamfunction_matrices->biharmonic[parity];
      for (size_t j = 0; j < spec_nitems_per_parity; j++) {
        const size_t index = i * spec_nitems[1] + j + spec_nitems_per_parity * parity;
        const double * const local_spec_streamfunction = spec_streamfunction + index;
        const double * const local_spec_streamfunction_advective = spec_advective + index;
        const double * const local_spec_buoyancy = spec_buoyancy + index;
        double * const local_streamfunction_explicit_previous =
          runge_kutta_buffers->explicit_previous + index;
        double * const local_streamfunction_explicit_current =
          runge_kutta_buffers->explicit_current + index;
        double * const local_streamfunction_implicit =
          runge_kutta_buffers->implicit + index;
        const double outer_lower_diagonal_value = j < 2
          ? 0.
          : *(local_spec_streamfunction - 2);
        const double inner_lower_diagonal_value = j < 1
          ? 0.
          : *(local_spec_streamfunction - 1);
        const double main_diagonal_value = *local_spec_streamfunction;
        const double inner_upper_diagonal_value = spec_nitems_per_parity - 2 < j
          ? 0.
          : *(local_spec_streamfunction + 1);
        const double outer_upper_diagonal_value = spec_nitems_per_parity - 3 < j
          ? 0.
          : *(local_spec_streamfunction + 2);
        *local_streamfunction_explicit_previous = *local_streamfunction_explicit_current;
        *local_streamfunction_explicit_current =
          // advection
          + *local_spec_streamfunction_advective
          // buoyancy
          + *local_spec_buoyancy;
        *local_streamfunction_implicit =
          // diffusion (fourth-order derivative in x)
          + diffusivity * pow(angular_wavenumber, 4.) * (
              + mass_matrix->outer_lower_diagonals[j] * outer_lower_diagonal_value
              + mass_matrix->inner_lower_diagonals[j] * inner_lower_diagonal_value
              + mass_matrix->main_diagonals[j] * main_diagonal_value
              + mass_matrix->inner_upper_diagonals[j] * inner_upper_diagonal_value
              + mass_matrix->outer_upper_diagonals[j] * outer_upper_diagonal_value
          )
          // diffusion (second-order derivative in x and y)
          - 2. * diffusivity * pow(angular_wavenumber, 2.) * (
              + stiffness_matrix->lower_diagonals[j]  * inner_lower_diagonal_value
              + stiffness_matrix->main_diagonals[j] * main_diagonal_value
              + stiffness_matrix->upper_diagonals[j] * inner_upper_diagonal_value
          )
          // diffusion (fourth-order derivative in y)
          + diffusivity * biharmonic_matrix[j] * main_diagonal_value;
      }
    }
  }
  return 0;
}

// prepare the left-hand-side systems,
//   which depend on the wavenumber, parity, and the (stage-dependent) diffusion factor
static int construct_implicit_systems(
    const double x_length,
    const size_t spec_nitems[NDIMS],
    const double diffusion_factor,
    const streamfunction_matrices_t * const matrices,
    pentadiagonal_t * const implicit_systems
) {
  const size_t nitems_per_parity = spec_nitems[1] / PARITY;
#pragma omp parallel for
  for (size_t i = 0; i < spec_nitems[0]; i++) {
    const double angular_wavenumber = compute_angular_wavenumber(spec_nitems[0], x_length, i);
    const double coefficient_mass =
      - pow(angular_wavenumber, 2.)
      - diffusion_factor * pow(angular_wavenumber, 4.);
    const double coefficient_stiffness =
      + 1.
      + 2. * diffusion_factor * pow(angular_wavenumber, 2.);
    const double coefficient_biharmonic =
      - diffusion_factor;
    for (size_t parity = 0; parity < PARITY; parity++) {
      const pentadiagonal_t * const mass_matrix = matrices->mass + parity;
      const tridiagonal_t * const stiffness_matrix = matrices->stiffness + parity;
      const double * const biharmonic_matrix = matrices->biharmonic[parity];
      pentadiagonal_t * const implicit = implicit_systems + i * PARITY + parity;
      for (size_t j = 0; j < nitems_per_parity; j++) {
        implicit->outer_lower_diagonals[j] = coefficient_mass * mass_matrix->outer_lower_diagonals[j];
        implicit->inner_lower_diagonals[j] =
          + coefficient_mass * mass_matrix->inner_lower_diagonals[j]
          + coefficient_stiffness * stiffness_matrix->lower_diagonals[j];
        implicit->main_diagonals[j] =
          + coefficient_mass * mass_matrix->main_diagonals[j]
          + coefficient_stiffness * stiffness_matrix->main_diagonals[j]
          + coefficient_biharmonic * biharmonic_matrix[j];
        implicit->inner_upper_diagonals[j] =
          + coefficient_mass * mass_matrix->inner_upper_diagonals[j]
          + coefficient_stiffness * stiffness_matrix->upper_diagonals[j];
        implicit->outer_upper_diagonals[j] = coefficient_mass * mass_matrix->outer_upper_diagonals[j];
      }
    }
  }
  return 0;
}

static int factorize_implicit_systems(
    const size_t nsystems,
    pentadiagonal_t * const implicit_systems
) {
#pragma omp parallel for
  for (size_t n = 0; n < nsystems; n++) {
    pentadiagonal_factorize(implicit_systems + n);
  }
  return 0;
}

static int solve_implicit_systems(
    const size_t spec_nitems[NDIMS],
    const pentadiagonal_t * const implicit_systems,
    double * const inouts
) {
  const size_t nitems_per_parity = spec_nitems[1] / PARITY;
#pragma omp parallel for
  for (size_t i = 0; i < spec_nitems[0]; i++) {
    for (size_t parity = 0; parity < PARITY; parity++) {
      pentadiagonal_solve(
          implicit_systems + i * PARITY + parity,
          inouts + i * spec_nitems[1] + nitems_per_parity * parity
      );
    }
  }
  return 0;
}

int streamfunction_update(
    const double x_length,
    const size_t spec_nitems[NDIMS],
    const runge_kutta_coefficient_t * const runge_kutta_coefficient,
    const double dt,
    const double implicit_parameter,
    const double diffusivity,
    const streamfunction_matrices_t * const streamfunction_matrices,
    const size_t nsystems,
    pentadiagonal_t * const implicit_systems,
    runge_kutta_buffers_t * const runge_kutta_buffers,
    double * const spec_streamfunction
) {
  if (0 != spec_nitems[1] % PARITY || spec_nitems[0] * PARITY != nsystems) {
    return 1;
  }
  runge_kutta_update(
      runge_kutta_coefficient,
      dt,
      runge_kutta_buffers
  );
  double * const increment = runge_kutta_buffers->increment;
  construct_implicit_systems(
      x_length,
      spec_nitems,
      runge_kutta_coefficient->implicit * implicit_parameter * dt * diffusivity,
      streamfunction_matrices,
      implicit_systems
  );
  factorize_implicit_systems(nsystems, implicit_systems);
  solve_implicit_systems(spec_nitems, implicit_systems, increment);
#pragma omp parallel for
  for (size_t n = 0; n < spec_nitems[0] * spec_nitems[1]; n++) {
    spec_streamfunction[n] += increment[n];
  }
  return 0;
}

