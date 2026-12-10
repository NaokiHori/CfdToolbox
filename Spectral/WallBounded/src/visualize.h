#if !defined(VISUALIZE_H)
#define VISUALIZE_H

#include <stddef.h> // size_t
#include <stdint.h> // uint8_t
#include "./rdft.h"

typedef struct {
  size_t width;
  size_t height;
} visualizer_resolution_t;

typedef struct {
  visualizer_resolution_t resolution;
  double * values;
  uint8_t * pixels;
  rdft_plan_t * rdft_plan;
} visualizer_t;

extern int visualizer_initialize(
    const visualizer_resolution_t * const visualizer_resolution,
    visualizer_t * const visualizer
);

extern int visualizer_finalize(
    visualizer_t * const visualizer
);

extern int visualize(
    visualizer_t * const visualizer,
    const size_t step,
    const size_t (* const spec_nitems)[NDIMS],
    const size_t (* const phys_nitems)[NDIMS],
    const double * const spec_temperature,
    const double * const spec_streamfunction
);

#endif // VISUALIZE_H
