#include <math.h>
#include "memory.h"
#include "tridiagonal.h"

int tridiagonal_initialize(
    const size_t nitems,
    tridiagonal_t * const tridiagonal
) {
  if (nitems < 2) {
    return 1;
  }
  tridiagonal->nitems = nitems;
  tridiagonal->lower_diagonals = memory_alloc(nitems, sizeof(double));
  tridiagonal->main_diagonals = memory_alloc(nitems, sizeof(double));
  tridiagonal->upper_diagonals = memory_alloc(nitems, sizeof(double));
  return 0;
}

int tridiagonal_finalize(
    tridiagonal_t * const tridiagonal
) {
  if (NULL == tridiagonal) {
    return 0;
  }
  memory_free(tridiagonal->lower_diagonals);
  memory_free(tridiagonal->main_diagonals);
  memory_free(tridiagonal->upper_diagonals);
  return 0;
}

int tridiagonal_solve(
    const tridiagonal_t * const tridiagonal,
    double * const inouts
) {
  if (NULL == tridiagonal) {
    return 1;
  }
  const size_t nitems = tridiagonal->nitems;
  const double * const lower_diagonals = tridiagonal->lower_diagonals;
  const double * const main_diagonals = tridiagonal->main_diagonals;
  const double * const upper_diagonals = tridiagonal->upper_diagonals;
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

int tridiagonal_factorize(
    tridiagonal_t * const tridiagonal
) {
  if (NULL == tridiagonal) {
    return 1;
  }
  const size_t nitems = tridiagonal->nitems;
  const double * const lower_diagonals = tridiagonal->lower_diagonals;
  double * const main_diagonals = tridiagonal->main_diagonals;
  double * const upper_diagonals = tridiagonal->upper_diagonals;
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

