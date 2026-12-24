#include <assert.h>
#include <stdio.h>
#include "memory.h"
#include "transform.h"
#include "./rdft.h"

#define N_SCRATCHPADS 2

struct transform_t {
  size_t spec_nitems[NDIMS];
  size_t phys_nitems[NDIMS];
  rdft_plan_t * rdft_plan;
  double * scratchpads[N_SCRATCHPADS];
};

static int compute_matrix_vector_multiplication(
    const size_t * const nitems,
    const double * const matrix,
    const double * const inputs,
    double * const outputs
) {
  for (size_t i = 0; i < nitems[0]; i++) {
    double * const output = outputs + i;
    *output = 0.;
    for (size_t j = 0; j < nitems[1]; j++) {
      *output += matrix[i * nitems[1] + j] * inputs[j];
    }
  }
  return 0;
}

int transform_initialize(
    const size_t spec_nitems[NDIMS],
    const size_t phys_nitems[NDIMS],
    transform_t ** const transform
) {
  for (size_t dim = 0; dim < NDIMS; dim++) {
    if (phys_nitems[dim] < spec_nitems[dim]) {
      fprintf(
          stderr,
          "invalid domain size: phys_nitems[%zu] < spec_nitems[%zu]\n",
          dim, dim
      );
      return 1;
    }
  }
  *transform = memory_alloc(1, sizeof(transform_t));
  for (size_t dim = 0; dim < NDIMS; dim++) {
    (*transform)->spec_nitems[dim] = spec_nitems[dim];
    (*transform)->phys_nitems[dim] = phys_nitems[dim];
  }
  if (0 != rdft_init_plan(phys_nitems[0], &(*transform)->rdft_plan)) {
    return 1;
  }
  for (size_t n = 0; n < N_SCRATCHPADS; n++) {
    (*transform)->scratchpads[n] = memory_alloc(
        phys_nitems[0] * phys_nitems[1],
        sizeof(double)
    );
  }
  return 0;
}

int transform_finalize(
    transform_t ** const transform
) {
  if (NULL == *transform) {
    return 0;
  }
  rdft_destroy_plan(&(*transform)->rdft_plan);
  for (size_t n = 0; n < N_SCRATCHPADS; n++) {
    memory_free((*transform)->scratchpads[n]);
  }
  memory_free(*transform);
  *transform = NULL;
  return 0;
}

int transform_get_spec_nitems(
    const transform_t * const transform,
    size_t spec_nitems[NDIMS]
) {
  for (size_t dim = 0; dim < NDIMS; dim++) {
    spec_nitems[dim] = transform->spec_nitems[dim];
  }
  return 0;
}

int transform_get_phys_nitems(
    const transform_t * const transform,
    size_t phys_nitems[NDIMS]
) {
  for (size_t dim = 0; dim < NDIMS; dim++) {
    phys_nitems[dim] = transform->phys_nitems[dim];
  }
  return 0;
}

static int discard(
    const size_t spec_nitems,
    const size_t phys_nitems,
    const double * const before,
    double * const after
) {
  assert(0 == spec_nitems % 2);
  for (size_t i = 0; i < spec_nitems / 2; i++) {
    after[i] = before[i];
  }
  after[spec_nitems / 2] = 0.;
  for (size_t i = 0; i < spec_nitems / 2 - 1; i++) {
    after[spec_nitems - 1 - i] = before[phys_nitems - 1 - i];
  }
  return 0;
}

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

int transform_forward(
    transform_t * const transform,
    const double * const legendre_operator,
    const double * const phys,
    double * const spec
) {
  const size_t * const spec_nitems = transform->spec_nitems;
  const size_t * const phys_nitems = transform->phys_nitems;
  const rdft_plan_t * const rdft_plan = transform->rdft_plan;
  double * (* const scratchpads)[N_SCRATCHPADS] = &transform->scratchpads;
#pragma omp parallel for
  for (size_t j = 0; j < phys_nitems[1]; j++) {
    rdft_execute_outofplace_forward_transform(
        rdft_plan,
        phys + j * phys_nitems[0],
        (*scratchpads)[0] + j * phys_nitems[0]
    );
  }
#pragma omp parallel for
  for (size_t j = 0; j < phys_nitems[1]; j++) {
    discard(
        spec_nitems[0],
        phys_nitems[0],
        (*scratchpads)[0] + j * phys_nitems[0],
        (*scratchpads)[1] + j * spec_nitems[0]
    );
  }
#pragma omp parallel for
  for (size_t j = 0; j < phys_nitems[1]; j++) {
    for (size_t i = 0; i < spec_nitems[0]; i++) {
      (*scratchpads)[0][i * phys_nitems[1] + j] =
        (*scratchpads)[1][j * spec_nitems[0] + i];
    }
  }
#pragma omp parallel for
  for (size_t i = 0; i < spec_nitems[0]; i++) {
    compute_matrix_vector_multiplication(
        (size_t []){spec_nitems[1], phys_nitems[1]},
        legendre_operator,
        (*scratchpads)[0] + i * phys_nitems[1],
        spec + i * spec_nitems[1]
    );
  }
  return 0;
}

int transform_backward(
    transform_t * const transform,
    const double * const legendre_operator,
    const double * const spec,
    double * const phys
) {
  const size_t * const spec_nitems = transform->spec_nitems;
  const size_t * const phys_nitems = transform->phys_nitems;
  const rdft_plan_t * const rdft_plan = transform->rdft_plan;
  double * (* const scratchpads)[N_SCRATCHPADS] = &transform->scratchpads;
#pragma omp parallel for
  for (size_t i = 0; i < spec_nitems[0]; i++) {
    compute_matrix_vector_multiplication(
        (size_t []){phys_nitems[1], spec_nitems[1]},
        legendre_operator,
        spec + i * spec_nitems[1],
        (*scratchpads)[0] + i * phys_nitems[1]
    );
  }
#pragma omp parallel for
  for (size_t i = 0; i < spec_nitems[0]; i++) {
    for (size_t j = 0; j < phys_nitems[1]; j++) {
      (*scratchpads)[1][j * spec_nitems[0] + i] =
        (*scratchpads)[0][i * phys_nitems[1] + j];
    }
  }
#pragma omp parallel for
  for (size_t j = 0; j < phys_nitems[1]; j++) {
    pad(
        spec_nitems[0],
        phys_nitems[0],
        (*scratchpads)[1] + j * spec_nitems[0],
        (*scratchpads)[0] + j * phys_nitems[0]
    );
  }
#pragma omp parallel for
  for (size_t j = 0; j < phys_nitems[1]; j++) {
    rdft_execute_outofplace_backward_transform(
        rdft_plan,
        (*scratchpads)[0] + j * phys_nitems[0],
        phys + j * phys_nitems[0]
    );
  }
  return 0;
}

