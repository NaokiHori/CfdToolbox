#include <math.h>
#include "memory.h"
#include "tridiagonal.h"

struct tridiagonal_solver_t {
  size_t nitems;
  double * lower_diagonals;
  double * main_diagonals;
  double * upper_diagonals;
};

int tridiagonal_solver_initialize(
    const size_t nitems,
    tridiagonal_solver_t ** const tridiagonal_solver
) {
  if (nitems < 2) {
    return 1;
  }
  *tridiagonal_solver = memory_alloc(1, sizeof(tridiagonal_solver_t));
  (*tridiagonal_solver)->nitems = nitems;
  (*tridiagonal_solver)->lower_diagonals = memory_alloc(nitems, sizeof(double));
  (*tridiagonal_solver)->main_diagonals = memory_alloc(nitems, sizeof(double));
  (*tridiagonal_solver)->upper_diagonals = memory_alloc(nitems, sizeof(double));
  return 0;
}

int tridiagonal_solver_finalize(
    tridiagonal_solver_t ** const tridiagonal_solver
) {
  if (NULL == *tridiagonal_solver) {
    return 0;
  }
  memory_free((*tridiagonal_solver)->lower_diagonals);
  memory_free((*tridiagonal_solver)->main_diagonals);
  memory_free((*tridiagonal_solver)->upper_diagonals);
  memory_free(*tridiagonal_solver);
  return 0;
}

int tridiagonal_solver_solve(
    const tridiagonal_solver_t * const tridiagonal_solver,
    double * const inouts
) {
  if (NULL == tridiagonal_solver) {
    return 1;
  }
  const size_t nitems = tridiagonal_solver->nitems;
  const double * const lower_diagonals = tridiagonal_solver->lower_diagonals;
  const double * const main_diagonals = tridiagonal_solver->main_diagonals;
  const double * const upper_diagonals = tridiagonal_solver->upper_diagonals;
  // forward sweep
  inouts[0] = main_diagonals[0] * inouts[0];
  for (size_t i = 1; i < nitems; i++) {
    inouts[i] = main_diagonals[i] * (
        inouts[i]
        -
        lower_diagonals[i] * inouts[i - 1]
    );
  }
  // backward substitution
  for (size_t j = 0; j < nitems - 1; j++) {
    const size_t i = nitems - j - 2;
    inouts[i] -= upper_diagonals[i] * inouts[i + 1];
  }
  return 0;
}

int tridiagonal_solver_set(
    tridiagonal_solver_t * const tridiagonal_solver
) {
  if (NULL == tridiagonal_solver) {
    return 1;
  }
  const size_t nitems = tridiagonal_solver->nitems;
  const double * const lower_diagonals = tridiagonal_solver->lower_diagonals;
  double * const main_diagonals = tridiagonal_solver->main_diagonals;
  double * const upper_diagonals = tridiagonal_solver->upper_diagonals;
  for (size_t i = 0; i < nitems; i++) {
    if (0 == i) {
      main_diagonals[i] = 1. / main_diagonals[i];
    } else {
      main_diagonals[i] = 1. / (
          main_diagonals[i]
          -
          lower_diagonals[i] * upper_diagonals[i - 1]
      );
    }
    upper_diagonals[i] *= main_diagonals[i];
  }
  return 0;
}

int tridiagonal_solver_get_diagonals(
    const tridiagonal_solver_t * const tridiagonal_solver,
    double ** const lower_diagonals,
    double ** const main_diagonals,
    double ** const upper_diagonals
) {
  if (NULL == tridiagonal_solver) {
    return 1;
  }
  *lower_diagonals = tridiagonal_solver->lower_diagonals;
  *main_diagonals = tridiagonal_solver->main_diagonals;
  *upper_diagonals = tridiagonal_solver->upper_diagonals;
  return 0;
}

