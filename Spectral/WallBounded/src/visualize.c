#include <assert.h>
#include <errno.h> // errno
#include <stdint.h> // uint8_t
#include <stdio.h> // snprintf
#include "legendre_polynomial.h"
#include "memory.h"
#include "parameter.h"
#include "streamfunction.h"
#include "./visualize.h"

#define MAX_FILE_NAME_LENGTH 128
#define ROOT_DIRECTORY "output/image"

static const size_t PIXEL_SIZE = 3;

static int pad(
    const size_t spec_nitems,
    const size_t phys_nitems,
    const double * const before,
    double * const after
) {
  assert(0 == spec_nitems % 2);
  for (size_t i = 0; i < phys_nitems; i++) {
    after[i] = 0.;
  }
  for (size_t i = 0; i < spec_nitems / 2 + 1; i++) {
    after[i] = before[i];
  }
  for (size_t i = 0; i < spec_nitems / 2 - 1; i++) {
    after[phys_nitems - 1 - i] = before[spec_nitems - 1 - i];
  }
  return 0;
}

static double get_image_y(
    const size_t resolution,
    const size_t index
) {
  return Y_LENGTH * (- 0.5 + 0.5 * (2 * index + 1) / resolution);
}

static int convert_temperature_in_y(
    const size_t spec_nitems,
    const size_t resolution,
    const double * const spectral_values,
    double * const pixel_values
) {
  double * const legendre = memory_alloc(spec_nitems + 2, sizeof(double));
  for (size_t j = 0; j < resolution; j++) {
    double * const pixel_value = pixel_values + j;
    const double y = get_image_y(resolution, j);
    legendre[0] = 1.;
    legendre[1] = y;
    for (size_t k = 0; k < spec_nitems; k++) {
      legendre[k + 2] = (
          + (2. * k + 3.) * y * legendre[k + 1]
          - (k + 1.) * legendre[k]
      ) / (k + 2.);
    }
    // sum all polynomial contributions
    *pixel_value = 0.;
    for (size_t k = 0; k < spec_nitems; k++) {
      size_t index = - 1;
      legendre_polynomial_to_index(
          spec_nitems,
          k,
          &index
      );
      *pixel_value += spectral_values[index] * (
          + legendre[k    ]
          - legendre[k + 2]
      );
    }
  }
  memory_free(legendre);
  return 0;
}

static int convert_streamfunction_in_y(
    const size_t spec_nitems,
    const size_t resolution,
    const double * const spectral_values,
    double * const pixel_values
) {
  double * const legendre = memory_alloc(spec_nitems + 4, sizeof(double));
  for (size_t j = 0; j < resolution; j++) {
    double * const pixel_value = pixel_values + j;
    const double y = get_image_y(resolution, j);
    legendre[0] = 1.;
    legendre[1] = y;
    for (size_t k = 0; k < spec_nitems + 2; k++) {
      legendre[k + 2] = (
          + (2. * k + 3.) * y * legendre[k + 1]
          - (k + 1.) * legendre[k]
      ) / (k + 2.);
    }
    // sum all polynomial contributions
    *pixel_value = 0.;
    for (size_t k = 0; k < spec_nitems; k++) {
      size_t index = - 1;
      legendre_polynomial_to_index(
          spec_nitems,
          k,
          &index
      );
      *pixel_value += spectral_values[index] * (
          + legendre[k]
          + streamfunction_compute_coefficient_2(k) * legendre[k + 2]
          + streamfunction_compute_coefficient_4(k) * legendre[k + 4]
      );
    }
  }
  memory_free(legendre);
  return 0;
}

static int convert(
    const rdft_plan_t * const rdft_plan,
    const size_t (* const spec_nitems)[NDIMS],
    const size_t (* const phys_nitems)[NDIMS],
    const size_t (* const resolution)[2],
    int (* const y_converter)(
        const size_t spec_nitems,
        const size_t resolution,
        const double * const spectral_values,
        double * const pixel_values
    ),
    const double * const spectral_values,
    double * const pixel_values
) {
  double * const buffers[2] = {
    memory_alloc((*spec_nitems)[0] * (*resolution)[1], sizeof(double)),
    memory_alloc((*spec_nitems)[0] * (*resolution)[1], sizeof(double)),
  };
  // convert y
  {
    double * const values = buffers[0];
    for (size_t i = 0; i < (*spec_nitems)[0]; i++) {
      y_converter(
          (*spec_nitems)[1],
          (*resolution)[1],
          spectral_values + i * (*spec_nitems)[1],
          values + i * (*resolution)[1]
      );
    }
  }
  // transpose
  {
    const double * const y_aligned = buffers[0];
    double * const x_aligned = buffers[1];
    for (size_t i = 0; i < (*spec_nitems)[0]; i++) {
      for (size_t j = 0; j < (*resolution)[1]; j++) {
        x_aligned[j * (*spec_nitems)[0] + i] =
          y_aligned[i * (*resolution)[1] + j];
      }
    }
  }
  // convert x
  {
    const double * const original = buffers[1];
    double * const padded = pixel_values;
    for (size_t j = 0; j < (*resolution)[1]; j++) {
      const double * const original_1d = original + j * (*spec_nitems)[0];
      double * const padded_1d = padded + j * (*resolution)[0];
      pad(
          (*spec_nitems)[0],
          (*resolution)[0],
          original_1d,
          padded_1d
      );
      rdft_execute_inplace_backward_transform(
          rdft_plan,
          padded_1d
      );
      // correct normalization of fft
      for (size_t i = 0; i < (*resolution)[0]; i++) {
        padded_1d[i] *= (*resolution)[0] / (*phys_nitems)[0];
      }
    }
  }
  memory_free(buffers[0]);
  memory_free(buffers[1]);
  return 0;
}

static double clamp(
    double value,
    const double min,
    const double max
) {
  value = value < min ? min : value;
  value = max < value ? max : value;
  return value;
}

static int temperature_to_pixels(
    const size_t (* const resolution)[2],
    const double * const values,
    uint8_t * const pixels
) {
  const double extrema[2] = {
    + 0.5 * TEMPERATURE_DIFFERENCE,
    - 0.5 * TEMPERATURE_DIFFERENCE,
  };
  for (size_t j = 0; j < (*resolution)[1]; j++) {
    for (size_t i = 0; i < (*resolution)[0]; i++) {
      const size_t index = j * (*resolution)[0] + i;
      const double y = get_image_y((*resolution)[1], j);
      const double value = - 1. + 2. * clamp(
          (values[index] + 0.5 * TEMPERATURE_DIFFERENCE * y - extrema[0]) / (extrema[1] - extrema[0]),
          0.,
          1.
      );
      pixels[PIXEL_SIZE * index + 0] = (uint8_t)(255 * (0. < value ? 1. * value : - 0.1 * value));
      pixels[PIXEL_SIZE * index + 1] = (uint8_t)(255 * (0. < value ? 0.5 * value : - 0.5 * value));
      pixels[PIXEL_SIZE * index + 2] = (uint8_t)(255 * (0. < value ? 0.1 * value : - 1. * value));
    }
  }
  return 0;
}

static int streamfunction_to_pixels(
    const size_t (* const resolution)[2],
    const double * const values,
    uint8_t * const pixels
) {
  const double extrema[2] = {
    - 0.01,
    + 0.01,
  };
  for (size_t j = 0; j < (*resolution)[1]; j++) {
    for (size_t i = 0; i < (*resolution)[0]; i++) {
      const size_t index = j * (*resolution)[0] + i;
      const double value = - 1. + 2. * clamp(
          (values[index] - extrema[0]) / (extrema[1] - extrema[0]),
          0.,
          1.
      );
      pixels[PIXEL_SIZE * index + 0] = (uint8_t)(255 * (0. < value ? 1. * value : - 0.1 * value));
      pixels[PIXEL_SIZE * index + 1] = (uint8_t)(255 * (0. < value ? 0.5 * value : - 0.5 * value));
      pixels[PIXEL_SIZE * index + 2] = (uint8_t)(255 * (0. < value ? 0.1 * value : - 1. * value));
    }
  }
  return 0;
}

static int output(
    const size_t step,
    const size_t (* const resolution)[2],
    const char dset_name[],
    const uint8_t * const pixels
) {
  int error_code = 0;
  char file_name[MAX_FILE_NAME_LENGTH] = {"\0"};
  const int written = snprintf(
      file_name,
      sizeof(file_name),
      ROOT_DIRECTORY "/%s%010zu.ppm",
      dset_name,
      step
  );
  if (written < 0 || sizeof(file_name) <= (size_t)written) {
    return 1;
  }
  errno = 0;
  FILE * const fp = fopen(file_name, "w");
  if (NULL == fp) {
    perror(file_name);
    return 1;
  }
  // write header
  if (fprintf(fp, "P6\n%zu %zu\n255\n", (*resolution)[0], (*resolution)[1]) < 0) {
    error_code = 1;
    goto abort;
  }
  // write data
  const size_t nitems = (*resolution)[0] * (*resolution)[1];
  if (nitems != fwrite(pixels, PIXEL_SIZE, nitems, fp)) {
    error_code = 1;
    goto abort;
  }
abort:
  if (NULL != fp) {
    fclose(fp);
  }
  return error_code;
}

int visualizer_initialize(
    const visualizer_resolution_t * const resolution,
    visualizer_t * const visualizer
) {
  visualizer->resolution = *resolution;
  double ** const values = &visualizer->values;
  uint8_t ** const pixels = &visualizer->pixels;
  *values = memory_alloc(
      resolution->width * resolution->height,
      sizeof(double)
  );
  *pixels = memory_alloc(
      PIXEL_SIZE * resolution->width * resolution->height,
      sizeof(uint8_t)
  );
  rdft_plan_t ** const rdft_plan = &visualizer->rdft_plan;
  if (0 != rdft_init_plan(resolution->width, rdft_plan)) {
    return 1;
  }
  return 0;
}

int visualizer_finalize(
    visualizer_t * const visualizer
) {
  memory_free(visualizer->values);
  memory_free(visualizer->pixels);
  rdft_destroy_plan(&visualizer->rdft_plan);
  return 0;
}

int visualize(
    visualizer_t * const visualizer,
    const size_t step,
    const size_t (* const spec_nitems)[NDIMS],
    const size_t (* const phys_nitems)[NDIMS],
    const double * const spec_temperature,
    const double * const spec_streamfunction
) {
  const size_t resolution[2] = {
    visualizer->resolution.width,
    visualizer->resolution.height,
  };
  const rdft_plan_t * const rdft_plan = visualizer->rdft_plan;
  double * const values = visualizer->values;
  uint8_t * const pixels = visualizer->pixels;
  // temperature
  {
    convert(rdft_plan, spec_nitems, phys_nitems, &resolution, convert_temperature_in_y, spec_temperature, values);
    temperature_to_pixels(&resolution, values, pixels);
    output(step, &resolution, "temperature", pixels);
  }
  // streamfunction
  {
    convert(rdft_plan, spec_nitems, phys_nitems, &resolution, convert_streamfunction_in_y, spec_streamfunction, values);
    streamfunction_to_pixels(&resolution, values, pixels);
    output(step, &resolution, "streamfunction", pixels);
  }
  return 0;
}

