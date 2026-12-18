#if !defined(LOG_H)
#define LOG_H

#include <stddef.h>
#include "legendre_polynomial.h"
#include "transform.h"

extern int log_initialize(
    void
);

extern int log_output(
    const size_t step,
    const double time,
    const double x_length,
    const double temperature_diffusivity,
    transform_t * const transform,
    const legendre_polynomial_t * const legendre_polynomial,
    const legendre_polynomial_transform_operators_t * const temperature_operators,
    const double * const spec_temperature
);

#endif // LOG_H
