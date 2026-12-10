#if !defined(PENTADIAGONAL_H)
#define PENTADIAGONAL_H

#include <stddef.h>

typedef struct {
  size_t nitems;
  double * outer_lower_diagonals;
  double * inner_lower_diagonals;
  double * main_diagonals;
  double * inner_upper_diagonals;
  double * outer_upper_diagonals;
} pentadiagonal_t;

typedef struct pentadiagonal_solver_t pentadiagonal_solver_t;

extern int pentadiagonal_solver_initialize(
    const size_t nitems,
    pentadiagonal_solver_t ** const pentadiagonal_solver
);

extern int pentadiagonal_solver_finalize(
    pentadiagonal_solver_t ** const pentadiagonal_solver
);

extern int pentadiagonal_solver_solve(
    const pentadiagonal_solver_t * const pentadiagonal_solver,
    double * const inouts
);

extern int pentadiagonal_solver_set(
    pentadiagonal_solver_t * const pentadiagonal_solver
);

extern int pentadiagonal_solver_get_diagonals(
    const pentadiagonal_solver_t * const pentadiagonal_solver,
    double ** const outer_lower_diagonals,
    double ** const inner_lower_diagonals,
    double ** const main_diagonals,
    double ** const inner_upper_diagonals,
    double ** const outer_upper_diagonals
);

#endif // PENTADIAGONAL_H
