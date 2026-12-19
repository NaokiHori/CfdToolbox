#if !defined(MONITOR_H)
#define MONITOR_H

#include <stddef.h>
#include "legendre_polynomial.h"
#include "transform.h"

extern int monitor_initialize(
    void
);

extern int monitor(
    const size_t step,
    const double time,
    const double x_length,
    const double temperature_diffusivity,
    const double momentum_diffusivity,
    transform_t * const transform,
    const legendre_polynomial_t * const legendre_polynomial,
    const legendre_polynomial_transform_operators_t * const temperature_operators,
    const legendre_polynomial_transform_operators_t * const streamfunction_operators,
    const double * const spec_temperature,
    const double * const spec_streamfunction
);

#endif // MONITOR_H
