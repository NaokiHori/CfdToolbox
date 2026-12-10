#include "memory.h"
#include "./scheduler.h"

struct scheduler_t {
  double frequency;
  double next;
};

int scheduler_initialize(
    scheduler_initialize_arguments_t arguments,
    scheduler_t ** const scheduler
) {
  *scheduler = NULL;
  *scheduler = memory_alloc(1, sizeof(scheduler_t));
  (*scheduler)->frequency = arguments.frequency;
  (*scheduler)->next = arguments.frequency;
  return 0;
}

int scheduler_finalize(
    scheduler_t ** const scheduler
) {
  if (NULL == *scheduler) {
    return 1;
  }
  memory_free(*scheduler);
  *scheduler = NULL;
  return 0;
}

int scheduler_get_next(
    const scheduler_t * const scheduler,
    double * const next
) {
  if (NULL == scheduler) {
    return 1;
  }
  *next = scheduler->next;
  return 0;
}

int scheduler_update_next(
    scheduler_t * const scheduler
) {
  if (NULL == scheduler) {
    return 1;
  }
  scheduler->next += scheduler->frequency;
  return 0;
}

