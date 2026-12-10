#include <math.h>
#include "legendre_polynomial.h"
#include "memory.h"
#include "pentadiagonal.h"
#include "streamfunction.h"

double streamfunction_compute_coefficient_2(
    const size_t wavenumber
) {
  return - 2. * (2. * wavenumber + 5.) / (2. * wavenumber + 7.);
}

double streamfunction_compute_coefficient_4(
    const size_t wavenumber
) {
  return (2. * wavenumber + 3.) / (2. * wavenumber + 7.);
}

int streamfunction_legendre_polynomial_transform_operators_initialize(
    const size_t spec_nitems,
    const size_t phys_nitems,
    const legendre_polynomial_t * const legendre_polynomial,
    const streamfunction_matrices_t * const streamfunction_matrices,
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
  *derivative_2 = memory_alloc(phys_nitems * spec_nitems, sizeof(double));
  *derivative_3 = memory_alloc(phys_nitems * spec_nitems, sizeof(double));
  double * const legendre = memory_alloc(phys_nitems * (spec_nitems + 4), sizeof(double));
  double * const legendre_derivative = memory_alloc(phys_nitems * (spec_nitems + 4), sizeof(double));
  double * const legendre_derivative_2 = memory_alloc(phys_nitems * (spec_nitems + 4), sizeof(double));
  double * const legendre_derivative_3 = memory_alloc(phys_nitems * (spec_nitems + 4), sizeof(double));
  const double * const roots = legendre_polynomial->roots;
  const double * const weights = legendre_polynomial->weights;
  // legendre operator
  for (size_t i = 0; i < phys_nitems; i++) {
    const double root = roots[i];
    legendre[i * (spec_nitems + 4) + 0] = 1.;
    legendre[i * (spec_nitems + 4) + 1] = root;
    for (size_t k = 2; k < spec_nitems + 4; k++) {
      legendre[i * (spec_nitems + 4) + k] =
        + (2. * k - 1.) / k * root * legendre[i * (spec_nitems + 4) + k - 1]
        - (k - 1.) / k * legendre[i * (spec_nitems + 4) + k - 2];
    }
  }
  for (size_t i = 0; i < phys_nitems; i++) {
    const double root = roots[i];
    legendre_derivative[i * (spec_nitems + 4) + 0] = 0.;
    for (size_t k = 1; k < spec_nitems + 4; k++) {
      legendre_derivative[i * (spec_nitems + 4) + k] =
        + k * legendre[i * (spec_nitems + 4) + k - 1]
        + root * legendre_derivative[i * (spec_nitems + 4) + k - 1];
    }
  }
  for (size_t i = 0; i < phys_nitems; i++) {
    const double root = roots[i];
    legendre_derivative_2[i * (spec_nitems + 4) + 0] = 0.;
    for (size_t k = 1; k < spec_nitems + 4; k++) {
      legendre_derivative_2[i * (spec_nitems + 4) + k] =
        + (k + 1) * legendre_derivative[i * (spec_nitems + 4) + k - 1]
        + root * legendre_derivative_2[i * (spec_nitems + 4) + k - 1];
    }
  }
  for (size_t i = 0; i < phys_nitems; i++) {
    const double root = roots[i];
    legendre_derivative_3[i * (spec_nitems + 4) + 0] = 0.;
    for (size_t k = 1; k < spec_nitems + 4; k++) {
      legendre_derivative_3[i * (spec_nitems + 4) + k] =
        + (k + 2) * legendre_derivative_2[i * (spec_nitems + 4) + k - 1]
        + root * legendre_derivative_3[i * (spec_nitems + 4) + k - 1];
    }
  }
  // backward operator
  for (size_t i = 0; i < phys_nitems; i++) {
    for (size_t k = 0; k < spec_nitems; k++) {
      (*backward)[i * spec_nitems + k] =
        + legendre[i * (spec_nitems + 4) + k]
        + streamfunction_compute_coefficient_2(k) * legendre[i * (spec_nitems + 4) + k + 2]
        + streamfunction_compute_coefficient_4(k) * legendre[i * (spec_nitems + 4) + k + 4];
    }
  }
  legendre_polynomial_rearrange_columns(phys_nitems, spec_nitems, *backward);
  // forward operators
  {
    for (size_t i = 0; i < phys_nitems; i++) {
      for (size_t k = 0; k < spec_nitems; k++) {
        const double value = weights[i] * (
            + legendre[i * (spec_nitems + 4) + k]
            + streamfunction_compute_coefficient_2(k) * legendre[i * (spec_nitems + 4) + k + 2]
            + streamfunction_compute_coefficient_4(k) * legendre[i * (spec_nitems + 4) + k + 4]
        );
        (*forward_weak)[k * phys_nitems + i] = value;
        (*forward)[k * phys_nitems + i] = value;
      }
    }
    legendre_polynomial_rearrange_rows(spec_nitems, phys_nitems, *forward_weak);
    legendre_polynomial_rearrange_rows(spec_nitems, phys_nitems, *forward);
    // apply inverse of mass matrix
    pentadiagonal_solver_t * pentadiagonal_solver = NULL;
    if (0 != pentadiagonal_solver_initialize(
        nitems_per_parity,
        &pentadiagonal_solver
    )) {
      return 1;
    }
    double * outer_lower_diagonals = NULL;
    double * inner_lower_diagonals = NULL;
    double * main_diagonals = NULL;
    double * inner_upper_diagonals = NULL;
    double * outer_upper_diagonals = NULL;
    if (0 != pentadiagonal_solver_get_diagonals(
        pentadiagonal_solver,
        &outer_lower_diagonals,
        &inner_lower_diagonals,
        &main_diagonals,
        &inner_upper_diagonals,
        &outer_upper_diagonals
    )) {
      return 1;
    }
    double * const buf = memory_alloc(spec_nitems, sizeof(double));
    for (size_t i = 0; i < phys_nitems; i++) {
      for (size_t k = 0; k < spec_nitems; k++) {
        buf[k] = (*forward)[k * phys_nitems + i];
      }
      // solve two (even/odd) pentadiagonal systems (mass matrix)
      for (size_t parity = 0; parity < PARITY; parity++) {
        const pentadiagonal_t * const mass = streamfunction_matrices->mass + parity;
        for (size_t n = 0; n < nitems_per_parity; n++) {
          outer_lower_diagonals[n] = mass->outer_lower_diagonals[n];
          inner_lower_diagonals[n] = mass->inner_lower_diagonals[n];
          main_diagonals[n] = mass->main_diagonals[n];
          inner_upper_diagonals[n] = mass->inner_upper_diagonals[n];
          outer_upper_diagonals[n] = mass->outer_upper_diagonals[n];
        }
        pentadiagonal_solver_set(pentadiagonal_solver);
        pentadiagonal_solver_solve(pentadiagonal_solver, buf + nitems_per_parity * parity);
      }
      for (size_t k = 0; k < spec_nitems; k++) {
        (*forward)[k * phys_nitems + i] = buf[k];
      }
    }
    pentadiagonal_solver_finalize(&pentadiagonal_solver);
    memory_free(buf);
  }
  // derivative operators
  for (size_t i = 0; i < phys_nitems; i++) {
    for (size_t k = 0; k < spec_nitems; k++) {
      (*derivative)[i * spec_nitems + k] =
        + legendre_derivative[i * (spec_nitems + 4) + k]
        + streamfunction_compute_coefficient_2(k) * legendre_derivative[i * (spec_nitems + 4) + k + 2]
        + streamfunction_compute_coefficient_4(k) * legendre_derivative[i * (spec_nitems + 4) + k + 4];
    }
  }
  legendre_polynomial_rearrange_columns(phys_nitems, spec_nitems, *derivative);
  for (size_t i = 0; i < phys_nitems; i++) {
    for (size_t k = 0; k < spec_nitems; k++) {
      (*derivative_2)[i * spec_nitems + k] =
        + legendre_derivative_2[i * (spec_nitems + 4) + k]
        + streamfunction_compute_coefficient_2(k) * legendre_derivative_2[i * (spec_nitems + 4) + k + 2]
        + streamfunction_compute_coefficient_4(k) * legendre_derivative_2[i * (spec_nitems + 4) + k + 4];
    }
  }
  legendre_polynomial_rearrange_columns(phys_nitems, spec_nitems, *derivative_2);
  for (size_t i = 0; i < phys_nitems; i++) {
    for (size_t k = 0; k < spec_nitems; k++) {
      (*derivative_3)[i * spec_nitems + k] =
        + legendre_derivative_3[i * (spec_nitems + 4) + k]
        + streamfunction_compute_coefficient_2(k) * legendre_derivative_3[i * (spec_nitems + 4) + k + 2]
        + streamfunction_compute_coefficient_4(k) * legendre_derivative_3[i * (spec_nitems + 4) + k + 4];
    }
  }
  legendre_polynomial_rearrange_columns(phys_nitems, spec_nitems, *derivative_3);
  memory_free(legendre);
  memory_free(legendre_derivative);
  memory_free(legendre_derivative_2);
  memory_free(legendre_derivative_3);
  return 0;
}

int streamfunction_legendre_polynomial_transform_operators_finalize(
    legendre_polynomial_transform_operators_t * const transform_operators
) {
  memory_free(transform_operators->forward);
  memory_free(transform_operators->backward);
  memory_free(transform_operators->forward_weak);
  memory_free(transform_operators->derivative);
  memory_free(transform_operators->derivative_2);
  memory_free(transform_operators->derivative_3);
  return 0;
}

int streamfunction_matrices_initialize(
    const size_t nitems,
    streamfunction_matrices_t * const streamfunction_matrices
) {
  if (0 != nitems % PARITY) {
    return 1;
  }
  const size_t nitems_per_parity = nitems / PARITY;
  // mass matrix
  for (size_t parity = 0; parity < PARITY; parity++) {
    pentadiagonal_t * const mass = streamfunction_matrices->mass + parity;
    double ** const outer_lower_diagonals = &mass->outer_lower_diagonals;
    double ** const inner_lower_diagonals = &mass->inner_lower_diagonals;
    double ** const main_diagonals = &mass->main_diagonals;
    double ** const inner_upper_diagonals = &mass->inner_upper_diagonals;
    double ** const outer_upper_diagonals = &mass->outer_upper_diagonals;
    *outer_lower_diagonals = memory_alloc(nitems_per_parity, sizeof(double));
    *inner_lower_diagonals = memory_alloc(nitems_per_parity, sizeof(double));
    *main_diagonals = memory_alloc(nitems_per_parity, sizeof(double));
    *inner_upper_diagonals = memory_alloc(nitems_per_parity, sizeof(double));
    *outer_upper_diagonals = memory_alloc(nitems_per_parity, sizeof(double));
    for (size_t i = 0; i < nitems_per_parity; i++) {
      size_t k = - 1;
      if (0 != legendre_polynomial_to_wavenumber(nitems, i + nitems_per_parity * parity, &k)) {
        return 1;
      }
      double * const outer_lower_diagonal = *outer_lower_diagonals + i;
      double * const inner_lower_diagonal = *inner_lower_diagonals + i;
      double * const main_diagonal = *main_diagonals + i;
      double * const inner_upper_diagonal = *inner_upper_diagonals + i;
      double * const outer_upper_diagonal = *outer_upper_diagonals + i;
      *outer_lower_diagonal = i < 2
        ? 0.
        : + 2. / (2. * k + 1.) * streamfunction_compute_coefficient_4(1. * k - 4.);
      *inner_lower_diagonal = i < 1
        ? 0.
        : + 2. / (2. * k + 1.) * streamfunction_compute_coefficient_2(1. * k - 2.)
          + 2. / (2. * k + 5.) * streamfunction_compute_coefficient_4(1. * k - 2.) * streamfunction_compute_coefficient_2(1. * k);
      *main_diagonal =
          + 2. / (2. * k + 1.)
          + 2. / (2. * k + 5.) * streamfunction_compute_coefficient_2(1. * k) * streamfunction_compute_coefficient_2(1. * k)
          + 2. / (2. * k + 9.) * streamfunction_compute_coefficient_4(1. * k) * streamfunction_compute_coefficient_4(1. * k);
      *inner_upper_diagonal = nitems_per_parity - 2 < i
        ? 0.
        : + 2. / (2. * k + 5.) * streamfunction_compute_coefficient_2(1. * k)
          + 2. / (2. * k + 9.) * streamfunction_compute_coefficient_2(1. * k + 2.) * streamfunction_compute_coefficient_4(1. * k);
      *outer_upper_diagonal = nitems_per_parity - 3 < i
        ? 0.
        : + 2. / (2. * k + 9.) * streamfunction_compute_coefficient_4(1. * k);
    }
  }
  // stiffness matrix
  for (size_t parity = 0; parity < PARITY; parity++) {
    tridiagonal_t * const stiffness = streamfunction_matrices->stiffness + parity;
    double ** const lower_diagonals = &stiffness->lower_diagonals;
    double ** const main_diagonals = &stiffness->main_diagonals;
    double ** const upper_diagonals = &stiffness->upper_diagonals;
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
      *lower_diagonal = i < 1
        ? 0.
        : + 2. * (2. * k - 1.);
      *main_diagonal = - 4. * (2. * k + 3.) * (2. * k + 5.) / (2. * k + 7.);
      *upper_diagonal = nitems_per_parity - 2 < i
        ? 0.
        : + 2. * (2. * k + 3.);
    }
  }
  // biharmonic matrix
  for (size_t parity = 0; parity < PARITY; parity++) {
    double ** const biharmonic = streamfunction_matrices->biharmonic + parity;
    *biharmonic = memory_alloc(nitems_per_parity, sizeof(double));
    for (size_t i = 0; i < nitems_per_parity; i++) {
      size_t k = - 1;
      if (0 != legendre_polynomial_to_wavenumber(nitems, i + nitems_per_parity * parity, &k)) {
        return 1;
      }
      (*biharmonic)[i] = + 2. * pow(2. * k + 3., 2.) * (2. * k + 5.);
    }
  }
  // mixed-mass matrix
  for (size_t parity = 0; parity < PARITY; parity++) {
    pentadiagonal_t * const mixed_mass = streamfunction_matrices->mixed_mass + parity;
    double ** const outer_lower_diagonals = &mixed_mass->outer_lower_diagonals;
    double ** const inner_lower_diagonals = &mixed_mass->inner_lower_diagonals;
    double ** const main_diagonals = &mixed_mass->main_diagonals;
    double ** const inner_upper_diagonals = &mixed_mass->inner_upper_diagonals;
    double ** const outer_upper_diagonals = &mixed_mass->outer_upper_diagonals;
    *outer_lower_diagonals = memory_alloc(nitems_per_parity, sizeof(double));
    *inner_lower_diagonals = memory_alloc(nitems_per_parity, sizeof(double));
    *main_diagonals = memory_alloc(nitems_per_parity, sizeof(double));
    *inner_upper_diagonals = memory_alloc(nitems_per_parity, sizeof(double));
    *outer_upper_diagonals = NULL; // not in use
    for (size_t i = 0; i < nitems_per_parity; i++) {
      size_t k = - 1;
      if (0 != legendre_polynomial_to_wavenumber(nitems, i + nitems_per_parity * parity, &k)) {
        return 1;
      }
      double * const outer_lower_diagonal = *outer_lower_diagonals + i;
      double * const inner_lower_diagonal = *inner_lower_diagonals + i;
      double * const main_diagonal = *main_diagonals + i;
      double * const inner_upper_diagonal = *inner_upper_diagonals + i;
      *outer_lower_diagonal = i < 2
        ? 0.
        : + 2. * streamfunction_compute_coefficient_4(k - 4) / (2. * k + 1.);
      *inner_lower_diagonal = i < 1
        ? 0.
        : + 2. * streamfunction_compute_coefficient_2(k - 2) / (2. * k + 1.)
          - 2. * streamfunction_compute_coefficient_4(k - 2) / (2. * k + 5.);
      *main_diagonal =
          + 2. / (2. * k + 1.)
          - 2. * streamfunction_compute_coefficient_2(k) / (2. * k + 5.);
      *inner_upper_diagonal = nitems_per_parity - 2 < i
        ? 0.
        : - 2. / (2. * k + 5.);
    }
  }
  // implicit solver (since the values change, only buffers are allocated)
  if (0 != pentadiagonal_solver_initialize(
      nitems_per_parity,
      &streamfunction_matrices->implicit_solver
  )) {
    return 1;
  }
  return 0;
}

int streamfunction_matrices_finalize(
    streamfunction_matrices_t * const streamfunction_matrices
) {
  for (size_t parity = 0; parity < PARITY; parity++) {
    memory_free(streamfunction_matrices->mass[parity].outer_lower_diagonals);
    memory_free(streamfunction_matrices->mass[parity].inner_lower_diagonals);
    memory_free(streamfunction_matrices->mass[parity].main_diagonals);
    memory_free(streamfunction_matrices->mass[parity].inner_upper_diagonals);
    memory_free(streamfunction_matrices->mass[parity].outer_upper_diagonals);
    memory_free(streamfunction_matrices->stiffness[parity].lower_diagonals);
    memory_free(streamfunction_matrices->stiffness[parity].main_diagonals);
    memory_free(streamfunction_matrices->stiffness[parity].upper_diagonals);
    memory_free(streamfunction_matrices->biharmonic[parity]);
    memory_free(streamfunction_matrices->mixed_mass[parity].outer_lower_diagonals);
    memory_free(streamfunction_matrices->mixed_mass[parity].inner_lower_diagonals);
    memory_free(streamfunction_matrices->mixed_mass[parity].main_diagonals);
    memory_free(streamfunction_matrices->mixed_mass[parity].inner_upper_diagonals);
    memory_free(streamfunction_matrices->mixed_mass[parity].outer_upper_diagonals);
  }
  pentadiagonal_solver_finalize(&streamfunction_matrices->implicit_solver);
  return 0;
}

