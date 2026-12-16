#if !defined(TRIDIAGONAL_H)
#define TRIDIAGONAL_H

#include <stddef.h>

typedef struct {
  size_t nitems;
  double * lower_diagonals;
  double * main_diagonals;
  double * upper_diagonals;
} tridiagonal_t;

extern int tridiagonal_initialize(
    const size_t nitems,
    tridiagonal_t * const tridiagonal
);

extern int tridiagonal_finalize(
    tridiagonal_t * const tridiagonal
);

extern int tridiagonal_solve(
    const tridiagonal_t * const tridiagonal,
    double * const inouts
);

extern int tridiagonal_factorize(
    tridiagonal_t * const tridiagonal
);

#endif // TRIDIAGONAL_H
