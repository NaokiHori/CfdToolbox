#if !defined(INTEGRATE_H)
#define INTEGRATE_H

#include "legendre_polynomial.h"
#include "streamfunction.h"
#include "temperature.h"
#include "transform.h"
#include "./flow_solver.h"

extern int integrate(
    const double x_length,
    const double temperature_diffusivity,
    const double momentum_diffusivity,
    transform_t * const transform,
    const legendre_polynomial_t * const legendre_polynomial,
    const legendre_polynomial_transform_operators_t * const temperature_operators,
    const legendre_polynomial_transform_operators_t * const streamfunction_operators,
    const temperature_matrices_t * const temperature_matrices,
    const streamfunction_matrices_t * const streamfunction_matrices,
    flow_solver_t * const flow_solver,
    double * const spec_temperature,
    double * const spec_streamfunction,
    double * const dt
);

#endif // INTEGRATE_H
