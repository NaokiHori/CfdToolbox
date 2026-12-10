#include <math.h>
#include "memory.h"
#include "pentadiagonal.h"

struct pentadiagonal_solver_t {
  size_t nitems;
  double * outer_lower_diagonals;
  double * inner_lower_diagonals;
  double * main_diagonals;
  double * inner_upper_diagonals;
  double * outer_upper_diagonals;
};

int pentadiagonal_solver_initialize(
    const size_t nitems,
    pentadiagonal_solver_t ** const pentadiagonal_solver
) {
  if (nitems < 2) {
    return 1;
  }
  *pentadiagonal_solver = memory_alloc(1, sizeof(pentadiagonal_solver_t));
  (*pentadiagonal_solver)->nitems = nitems;
  double ** const outer_lower_diagonals = &(*pentadiagonal_solver)->outer_lower_diagonals;
  double ** const inner_lower_diagonals = &(*pentadiagonal_solver)->inner_lower_diagonals;
  double ** const main_diagonals = &(*pentadiagonal_solver)->main_diagonals;
  double ** const inner_upper_diagonals = &(*pentadiagonal_solver)->inner_upper_diagonals;
  double ** const outer_upper_diagonals = &(*pentadiagonal_solver)->outer_upper_diagonals;
  *outer_lower_diagonals = memory_alloc(nitems, sizeof(double));
  *inner_lower_diagonals = memory_alloc(nitems, sizeof(double));
  *main_diagonals = memory_alloc(nitems, sizeof(double));
  *inner_upper_diagonals = memory_alloc(nitems, sizeof(double));
  *outer_upper_diagonals = memory_alloc(nitems, sizeof(double));
  return 0;
}

int pentadiagonal_solver_finalize(
    pentadiagonal_solver_t ** const pentadiagonal_solver
) {
  if (NULL == *pentadiagonal_solver) {
    return 0;
  }
  memory_free((*pentadiagonal_solver)->outer_lower_diagonals);
  memory_free((*pentadiagonal_solver)->inner_lower_diagonals);
  memory_free((*pentadiagonal_solver)->main_diagonals);
  memory_free((*pentadiagonal_solver)->inner_upper_diagonals);
  memory_free((*pentadiagonal_solver)->outer_upper_diagonals);
  memory_free(*pentadiagonal_solver);
  return 0;
}

int pentadiagonal_solver_solve(
    const pentadiagonal_solver_t * const pentadiagonal_solver,
    double * const inouts
) {
  if (NULL == pentadiagonal_solver) {
    return 1;
  }
  const size_t nitems = pentadiagonal_solver->nitems;
  const double * const outer_lower_diagonals = pentadiagonal_solver->outer_lower_diagonals;
  const double * const inner_lower_diagonals = pentadiagonal_solver->inner_lower_diagonals;
  const double * const main_diagonals = pentadiagonal_solver->main_diagonals;
  const double * const inner_upper_diagonals = pentadiagonal_solver->inner_upper_diagonals;
  const double * const outer_upper_diagonals = pentadiagonal_solver->outer_upper_diagonals;
  // forward sweep
  {
    const size_t i = 0;
    inouts[i] = main_diagonals[i] * inouts[i];
  }
  {
    const size_t i = 1;
    inouts[i] = main_diagonals[i] * (
        inouts[i]
        -
        inner_lower_diagonals[i] * inouts[i - 1]
    );
  }
  for (size_t i = 2; i < nitems; i++) {
    inouts[i] = main_diagonals[i] * (
        inouts[i]
        -
        inner_lower_diagonals[i] * inouts[i - 1]
        -
        outer_lower_diagonals[i] * inouts[i - 2]
    );
  }
  // backward substitution
  {
    const size_t i = nitems - 2;
    inouts[i] -= inner_upper_diagonals[i] * inouts[i + 1];
  }
  for (size_t j = 0; j < nitems - 2; j++) {
    const size_t i = nitems - j - 3;
    inouts[i] -=
      + inner_upper_diagonals[i] * inouts[i + 1]
      + outer_upper_diagonals[i] * inouts[i + 2];
  }
  return 0;
}

int pentadiagonal_solver_set(
    pentadiagonal_solver_t * const pentadiagonal_solver
) {
  if (NULL == pentadiagonal_solver) {
    return 1;
  }
  const size_t nitems = pentadiagonal_solver->nitems;
  const double * const outer_lower_diagonals = pentadiagonal_solver->outer_lower_diagonals;
  double * const inner_lower_diagonals = pentadiagonal_solver->inner_lower_diagonals;
  double * const main_diagonals = pentadiagonal_solver->main_diagonals;
  double * const inner_upper_diagonals = pentadiagonal_solver->inner_upper_diagonals;
  double * const outer_upper_diagonals = pentadiagonal_solver->outer_upper_diagonals;
  for (size_t i = 0; i < nitems; i++) {
    // inner-lower
    if (0 == i) {
      inner_lower_diagonals[i] = nan("");
    } else if(1 == i) {
      inner_lower_diagonals[i] = inner_lower_diagonals[i];
    } else {
      inner_lower_diagonals[i] -=
        outer_lower_diagonals[i] * inner_upper_diagonals[i - 2];
    }
    // main
    if (0 == i) {
      main_diagonals[i] = 1. / main_diagonals[i];
    } else if (1 == i) {
      main_diagonals[i] = 1. / (
          main_diagonals[i]
          -
          inner_lower_diagonals[i] * inner_upper_diagonals[i - 1]
      );
    } else {
      main_diagonals[i] = 1. / (
          main_diagonals[i]
          -
          inner_lower_diagonals[i] * inner_upper_diagonals[i - 1]
          -
          outer_lower_diagonals[i] * outer_upper_diagonals[i - 2]
      );
    }
    // inner-upper
    if (0 == i) {
      inner_upper_diagonals[i] *= main_diagonals[i];
    } else {
      inner_upper_diagonals[i] = main_diagonals[i] * (
          inner_upper_diagonals[i]
          -
          inner_lower_diagonals[i] * outer_upper_diagonals[i - 1]
      );
    }
    // outer-upper
    outer_upper_diagonals[i] *= main_diagonals[i];
  }
  return 0;
}

int pentadiagonal_solver_get_diagonals(
    const pentadiagonal_solver_t * const pentadiagonal_solver,
    double ** const outer_lower_diagonals,
    double ** const inner_lower_diagonals,
    double ** const main_diagonals,
    double ** const inner_upper_diagonals,
    double ** const outer_upper_diagonals
) {
  if (NULL == pentadiagonal_solver) {
    return 1;
  }
  *outer_lower_diagonals = pentadiagonal_solver->outer_lower_diagonals;
  *inner_lower_diagonals = pentadiagonal_solver->inner_lower_diagonals;
  *main_diagonals = pentadiagonal_solver->main_diagonals;
  *inner_upper_diagonals = pentadiagonal_solver->inner_upper_diagonals;
  *outer_upper_diagonals = pentadiagonal_solver->outer_upper_diagonals;
  return 0;
}

