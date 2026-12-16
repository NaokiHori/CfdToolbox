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

extern int pentadiagonal_initialize(
    const size_t nitems,
    pentadiagonal_t * const pentadiagonal
);

extern int pentadiagonal_finalize(
    pentadiagonal_t * const pentadiagonal
);

extern int pentadiagonal_solve(
    const pentadiagonal_t * const pentadiagonal,
    double * const inouts
);

extern int pentadiagonal_factorize(
    pentadiagonal_t * const pentadiagonal
);

#endif // PENTADIAGONAL_H
