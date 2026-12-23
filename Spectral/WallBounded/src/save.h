#if !defined(SAVE_H)
#define SAVE_H

#include <stddef.h> // size_t

extern int save(
    const size_t index,
    const size_t step,
    const double time,
    const size_t (* const spec_nitems)[NDIMS],
    const double * const spec_temperature,
    const double * const spec_streamfunction
);

#endif // SAVE_H
