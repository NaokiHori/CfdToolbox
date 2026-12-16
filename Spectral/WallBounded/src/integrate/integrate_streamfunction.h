#if !defined(INTEGRATE_STREAMFUNCTION_H)
#define INTEGRATE_STREAMFUNCTION_H

#include <stddef.h>
#include "legendre_polynomial.h"
#include "pentadiagonal.h"
#include "runge_kutta.h"
#include "streamfunction.h"
#include "transform.h"

extern int streamfunction_compute_advective_term(
    transform_t * const transform,
    const legendre_polynomial_transform_operators_t * const operators,
    const double * const phys_streamfunction_x_derivative,
    const double * const phys_streamfunction_y_derivative,
    const double * const phys_streamfunction_x_derivative_3,
    const double * const phys_streamfunction_y_derivative_3,
    const double * const phys_streamfunction_x_derivative_y_derivative_2,
    const double * const phys_streamfunction_x_derivative_2_y_derivative,
    double * const phys_advective,
    double * const spec_advective
);

extern int streamfunction_compute_shift(
    const double x_length,
    const size_t spec_nitems[NDIMS],
    const streamfunction_matrices_t * const streamfunction_matrices,
    const double * const spec_streamfunction,
    double * const spec_shifted
);

extern int streamfunction_compute_right_hand_side(
    const double x_length,
    const size_t spec_nitems[NDIMS],
    const double diffusivity,
    const streamfunction_matrices_t * const streamfunction_matrices,
    const double * const spec_streamfunction,
    const double * const spec_advective,
    const double * const spec_buoyancy,
    runge_kutta_buffers_t * const runge_kutta_buffers
);

extern int streamfunction_update(
    const double x_length,
    const size_t spec_nitems[NDIMS],
    const runge_kutta_coefficient_t * const runge_kutta_coefficient,
    const double dt,
    const double implicit_parameter,
    const double diffusivity,
    const streamfunction_matrices_t * const streamfunction_matrices,
    const size_t nsystems,
    pentadiagonal_t * const implicit_systems,
    runge_kutta_buffers_t * const runge_kutta_buffers,
    double * const spec_streamfunction
);

#endif // INTEGRATE_STREAMFUNCTION_H
