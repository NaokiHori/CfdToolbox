#if !defined(TRIDIAGONAL_H)
#define TRIDIAGONAL_H

#include <stddef.h>

typedef struct {
  size_t nitems;
  double * lower_diagonals;
  double * main_diagonals;
  double * upper_diagonals;
} tridiagonal_t;

typedef struct tridiagonal_solver_t tridiagonal_solver_t;

extern int tridiagonal_solver_initialize(
    const size_t nitems,
    tridiagonal_solver_t ** const tridiagonal_solver
);

extern int tridiagonal_solver_finalize(
    tridiagonal_solver_t ** const tridiagonal_solver
);

extern int tridiagonal_solver_solve(
    const tridiagonal_solver_t * const tridiagonal_solver,
    double * const inouts
);

extern int tridiagonal_solver_set(
    tridiagonal_solver_t * const tridiagonal_solver
);

extern int tridiagonal_solver_get_diagonals(
    const tridiagonal_solver_t * const tridiagonal_solver,
    double ** const lower_diagonals,
    double ** const main_diagonals,
    double ** const upper_diagonals
);

#endif // TRIDIAGONAL_H
