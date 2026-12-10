#if !defined(TIME_STEP_H)
#define TIME_STEP_H

#include <stddef.h>

extern int compute_time_step_size(
    const double x_length,
    const size_t phys_nitems[2],
    const double * const ys,
    const double * const ux,
    const double * const uy,
    const double max_time_step_size,
    const double safety_factor,
    double * const time_step_size
);

#endif // TIME_STEP_H
