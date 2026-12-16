#if !defined(INTEGRATE_TEMPERATURE_H)
#define INTEGRATE_TEMPERATURE_H

#include <stddef.h>
#include "legendre_polynomial.h"
#include "runge_kutta.h"
#include "temperature.h"
#include "transform.h"
#include "tridiagonal.h"

extern int temperature_compute_advective_term(
    transform_t * const transform,
    const legendre_polynomial_transform_operators_t * const operators,
    const double * const phys_streamfunction_x_derivative,
    const double * const phys_streamfunction_y_derivative,
    const double * const phys_temperature_x_derivative,
    const double * const phys_temperature_y_derivative,
    double * const phys_advective,
    double * const spec_advective
);

extern int temperature_compute_buoyancy(
    const double x_length,
    const size_t spec_nitems[NDIMS],
    const temperature_matrices_t * const temperature_matrices,
    const double * const spec_temperature,
    double * const spec_buoyancy
);

extern int temperature_compute_right_hand_side(
    const double x_length,
    const size_t spec_nitems[NDIMS],
    const double diffusivity,
    const temperature_matrices_t * const temperature_matrices,
    const double * const spec_temperature,
    const double * const spec_advective,
    const double * const spec_shifted,
    runge_kutta_buffers_t * const runge_kutta_buffers
);

extern int temperature_update(
    const double x_length,
    const size_t spec_nitems[NDIMS],
    const runge_kutta_coefficient_t * const runge_kutta_coefficient,
    const double dt,
    const double implicit_parameter,
    const double diffusivity,
    const temperature_matrices_t * const temperature_matrices,
    const size_t nsystems,
    tridiagonal_t * const implicit_systems,
    runge_kutta_buffers_t * const runge_kutta_buffers,
    double * const spec_temperature
);

#endif // INTEGRATE_TEMPERATURE_H
