#if !defined(LOG_H)
#define LOG_H

#include <stddef.h>
#include "transform.h"

extern int log_initialize(
    void
);

extern int log_output(
    const size_t step,
    const double time,
    const double x_length,
    const double temperature_diffusivity,
    const transform_t * const transform,
    const double * const spec_temperature
);

#endif // LOG_H
