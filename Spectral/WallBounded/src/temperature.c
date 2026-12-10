#include <math.h>
#include "legendre_polynomial.h"
#include "memory.h"
#include "streamfunction.h"
#include "temperature.h"

int temperature_legendre_polynomial_transform_operators_initialize(
    const size_t spec_nitems,
    const size_t phys_nitems,
    const legendre_polynomial_t * const legendre_polynomial,
    const temperature_matrices_t * const temperature_matrices,
    legendre_polynomial_transform_operators_t * const transform_operators
) {
  const size_t nitems_per_parity = spec_nitems / PARITY;
  double ** const forward = &transform_operators->forward;
  double ** const backward = &transform_operators->backward;
  double ** const forward_weak = &transform_operators->forward_weak;
  double ** const derivative = &transform_operators->derivative;
  double ** const derivative_2 = &transform_operators->derivative_2;
  double ** const derivative_3 = &transform_operators->derivative_3;
  *forward = memory_alloc(phys_nitems * spec_nitems, sizeof(double));
  *backward = memory_alloc(phys_nitems * spec_nitems, sizeof(double));
  *forward_weak = memory_alloc(phys_nitems * spec_nitems, sizeof(double));
  *derivative = memory_alloc(phys_nitems * spec_nitems, sizeof(double));
  *derivative_2 = NULL;
  *derivative_3 = NULL;
  double * const legendre = memory_alloc(phys_nitems * (spec_nitems + 2), sizeof(double));
  double * const legendre_derivative = memory_alloc(phys_nitems * (spec_nitems + 2), sizeof(double));
  const double * const roots = legendre_polynomial->roots;
  const double * const weights = legendre_polynomial->weights;
  // legendre operator
  for (size_t i = 0; i < phys_nitems; i++) {
    const double root = roots[i];
    legendre[i * (spec_nitems + 2) + 0] = 1.;
    legendre[i * (spec_nitems + 2) + 1] = root;
    for (size_t k = 2; k < spec_nitems + 2; k++) {
      legendre[i * (spec_nitems + 2) + k] =
        + (2. * k - 1.) / k * root * legendre[i * (spec_nitems + 2) + k - 1]
        - (k - 1.) / k * legendre[i * (spec_nitems + 2) + k - 2];
    }
  }
  for (size_t i = 0; i < phys_nitems; i++) {
    const double root = roots[i];
    legendre_derivative[i * (spec_nitems + 2) + 0] = 0.;
    for (size_t k = 1; k < spec_nitems + 2; k++) {
      legendre_derivative[i * (spec_nitems + 2) + k] =
        + k * legendre[i * (spec_nitems + 2) + k - 1]
        + root * legendre_derivative[i * (spec_nitems + 2) + k - 1];
    }
  }
  // backward operator
  for (size_t i = 0; i < phys_nitems; i++) {
    for (size_t k = 0; k < spec_nitems; k++) {
      (*backward)[i * spec_nitems + k] =
        + legendre[i * (spec_nitems + 2) + k]
        - legendre[i * (spec_nitems + 2) + k + 2];
    }
  }
  legendre_polynomial_rearrange_columns(phys_nitems, spec_nitems, *backward);
  // forward operators
  {
    for (size_t i = 0; i < phys_nitems; i++) {
      for (size_t k = 0; k < spec_nitems; k++) {
        const double value = weights[i] * (
            + legendre[i * (spec_nitems + 2) + k]
            - legendre[i * (spec_nitems + 2) + k + 2]
        );
        (*forward_weak)[k * phys_nitems + i] = value;
        (*forward)[k * phys_nitems + i] = value;
      }
    }
    legendre_polynomial_rearrange_rows(spec_nitems, phys_nitems, *forward_weak);
    legendre_polynomial_rearrange_rows(spec_nitems, phys_nitems, *forward);
    // apply inverse of mass matrix
    tridiagonal_solver_t * mass_matrix_solver = NULL;
    if (0 != tridiagonal_solver_initialize(
        nitems_per_parity,
        &mass_matrix_solver
    )) {
      return 1;
    }
    double * lower_diagonals = NULL;
    double * main_diagonals = NULL;
    double * upper_diagonals = NULL;
    if (0 != tridiagonal_solver_get_diagonals(
        mass_matrix_solver,
        &lower_diagonals,
        &main_diagonals,
        &upper_diagonals
    )) {
      return 1;
    }
    double * const buf = memory_alloc(spec_nitems, sizeof(double));
    for (size_t i = 0; i < phys_nitems; i++) {
      for (size_t k = 0; k < spec_nitems; k++) {
        buf[k] = (*forward)[k * phys_nitems + i];
      }
      // solve two (even/odd) tridiagonal systems (mass matrix)
      for (size_t parity = 0; parity < PARITY; parity++) {
        const tridiagonal_t * const tridiagonal = temperature_matrices->mass + parity;
        for (size_t n = 0; n < nitems_per_parity; n++) {
          lower_diagonals[n] = tridiagonal->lower_diagonals[n];
        }
        for (size_t n = 0; n < nitems_per_parity; n++) {
          main_diagonals[n] = tridiagonal->main_diagonals[n];
        }
        for (size_t n = 0; n < nitems_per_parity; n++) {
          upper_diagonals[n] = tridiagonal->upper_diagonals[n];
        }
        tridiagonal_solver_set(mass_matrix_solver);
        tridiagonal_solver_solve(mass_matrix_solver, buf + nitems_per_parity * parity);
      }
      for (size_t k = 0; k < spec_nitems; k++) {
        (*forward)[k * phys_nitems + i] = buf[k];
      }
    }
    tridiagonal_solver_finalize(&mass_matrix_solver);
    memory_free(buf);
  }
  // derivative operator
  for (size_t i = 0; i < phys_nitems; i++) {
    for (size_t k = 0; k < spec_nitems; k++) {
      (*derivative)[i * spec_nitems + k] =
        + legendre_derivative[i * (spec_nitems + 2) + k]
        - legendre_derivative[i * (spec_nitems + 2) + k + 2];
    }
  }
  legendre_polynomial_rearrange_columns(phys_nitems, spec_nitems, *derivative);
  memory_free(legendre);
  memory_free(legendre_derivative);
  return 0;
}

int temperature_legendre_polynomial_transform_operators_finalize(
    legendre_polynomial_transform_operators_t * const transform_operators
) {
  memory_free(transform_operators->forward);
  memory_free(transform_operators->backward);
  memory_free(transform_operators->forward_weak);
  memory_free(transform_operators->derivative);
  return 0;
}

int temperature_matrices_initialize(
    const size_t nitems,
    temperature_matrices_t * const temperature_matrices
) {
  if (0 != nitems % PARITY) {
    return 1;
  }
  const size_t nitems_per_parity = nitems / PARITY;
  // mass matrix
  for (size_t parity = 0; parity < PARITY; parity++) {
    tridiagonal_t * const mass = temperature_matrices->mass + parity;
    double ** const lower_diagonals = &mass->lower_diagonals;
    double ** const main_diagonals = &mass->main_diagonals;
    double ** const upper_diagonals = &mass->upper_diagonals;
    *lower_diagonals = memory_alloc(nitems_per_parity, sizeof(double));
    *main_diagonals = memory_alloc(nitems_per_parity, sizeof(double));
    *upper_diagonals = memory_alloc(nitems_per_parity, sizeof(double));
    for (size_t i = 0; i < nitems_per_parity; i++) {
      size_t k = - 1;
      if (0 != legendre_polynomial_to_wavenumber(nitems, i + nitems_per_parity * parity, &k)) {
        return 1;
      }
      double * const lower_diagonal = *lower_diagonals + i;
      double * const main_diagonal = *main_diagonals + i;
      double * const upper_diagonal = *upper_diagonals + i;
      *lower_diagonal = - 2. / (2. * k + 1.);
      *upper_diagonal = - 2. / (2. * k + 5.);
      *main_diagonal = (
          + 2. / (2. * k + 1.)
          + 2. / (2. * k + 5.)
      );
    }
  }
  // stiffness matrix
  for (size_t parity = 0; parity < PARITY; parity++) {
    double ** const stiffness = temperature_matrices->stiffness + parity;
    *stiffness = memory_alloc(nitems_per_parity, sizeof(double));
    for (size_t i = 0; i < nitems_per_parity; i++) {
      size_t k = - 1;
      if (0 != legendre_polynomial_to_wavenumber(nitems, i + nitems_per_parity * parity, &k)) {
        return 1;
      }
      (*stiffness)[i] = - 2. * (2. * k + 3.);
    }
  }
  // mixed-mass matrix
  for (size_t parity = 0; parity < PARITY; parity++) {
    pentadiagonal_t * const mixed_mass = temperature_matrices->mixed_mass + parity;
    double ** const outer_lower_diagonals = &mixed_mass->outer_lower_diagonals;
    double ** const inner_lower_diagonals = &mixed_mass->inner_lower_diagonals;
    double ** const main_diagonals = &mixed_mass->main_diagonals;
    double ** const inner_upper_diagonals = &mixed_mass->inner_upper_diagonals;
    double ** const outer_upper_diagonals = &mixed_mass->outer_upper_diagonals;
    *outer_lower_diagonals = NULL; // not in use
    *inner_lower_diagonals = memory_alloc(nitems_per_parity, sizeof(double));
    *main_diagonals = memory_alloc(nitems_per_parity, sizeof(double));
    *inner_upper_diagonals = memory_alloc(nitems_per_parity, sizeof(double));
    *outer_upper_diagonals = memory_alloc(nitems_per_parity, sizeof(double));
    for (size_t i = 0; i < nitems_per_parity; i++) {
      size_t k = - 1;
      if (0 != legendre_polynomial_to_wavenumber(nitems, i + nitems_per_parity * parity, &k)) {
        return 1;
      }
      double * const inner_lower_diagonal = *inner_lower_diagonals + i;
      double * const main_diagonal = *main_diagonals + i;
      double * const inner_upper_diagonal = *inner_upper_diagonals + i;
      double * const outer_upper_diagonal = *outer_upper_diagonals + i;
      *inner_lower_diagonal = i < 1
        ? 0.
        : - 2. / (2. * k + 1.);
      *main_diagonal =
          + 2. / (2. * k + 1.)
          - 2. * streamfunction_compute_coefficient_2(k) / (2. * k + 5.);
      *inner_upper_diagonal = nitems_per_parity - 2 < i
        ? 0.
        : + 2. * streamfunction_compute_coefficient_2(k) / (2. * k + 5.)
          - 2. * streamfunction_compute_coefficient_4(k) / (2. * k + 9.);
      *outer_upper_diagonal = nitems_per_parity - 3 < i
        ? 0.
        : + 2. * streamfunction_compute_coefficient_4(k) / (2. * k + 9.);
    }
  }
  // implicit solver (since the values change, only buffers are allocated)
  if (0 != tridiagonal_solver_initialize(
      nitems_per_parity,
      &temperature_matrices->implicit_solver
  )) {
    return 1;
  }
  return 0;
}

int temperature_matrices_finalize(
    temperature_matrices_t * const temperature_matrices
) {
  for (size_t parity = 0; parity < PARITY; parity++) {
    memory_free(temperature_matrices->mass[parity].lower_diagonals);
    memory_free(temperature_matrices->mass[parity].main_diagonals);
    memory_free(temperature_matrices->mass[parity].upper_diagonals);
    memory_free(temperature_matrices->stiffness[parity]);
    memory_free(temperature_matrices->mixed_mass[parity].outer_lower_diagonals);
    memory_free(temperature_matrices->mixed_mass[parity].inner_lower_diagonals);
    memory_free(temperature_matrices->mixed_mass[parity].main_diagonals);
    memory_free(temperature_matrices->mixed_mass[parity].inner_upper_diagonals);
    memory_free(temperature_matrices->mixed_mass[parity].outer_upper_diagonals);
  }
  tridiagonal_solver_finalize(&temperature_matrices->implicit_solver);
  return 0;
}

