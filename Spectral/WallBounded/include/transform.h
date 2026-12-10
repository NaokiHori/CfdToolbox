#if !defined(TRANSFORM_H)
#define TRANSFORM_H

#include <stddef.h>

typedef struct transform_t transform_t;

extern int transform_initialize(
    const size_t spec_nitems[NDIMS],
    const size_t phys_nitems[NDIMS],
    transform_t ** const transform
);

extern int transform_finalize(
    transform_t ** const transform
);

extern int transform_get_spec_nitems(
    const transform_t * const transform,
    size_t spec_nitems[NDIMS]
);

extern int transform_get_phys_nitems(
    const transform_t * const transform,
    size_t phys_nitems[NDIMS]
);

extern int transform_forward(
    transform_t * const transform,
    const double * const legendre_operator,
    const double * const phys,
    double * const spec
);

extern int transform_backward(
    transform_t * const transform,
    const double * const legendre_operator,
    const double * const spec,
    double * const phys
);

#endif // TRANSFORM_H
