#if !defined(SCHEDULER_H)
#define SCHEDULER_H

typedef struct scheduler_t scheduler_t;

typedef struct {
  const double frequency;
} scheduler_initialize_arguments_t;

extern int scheduler_initialize(
    scheduler_initialize_arguments_t arguments,
    scheduler_t ** const scheduler
);

extern int scheduler_finalize(
    scheduler_t ** const scheduler
);

extern int scheduler_get_next(
    const scheduler_t * const scheduler,
    double * const next
);

extern int scheduler_update_next(
    scheduler_t * const scheduler
);

#endif // SCHEDULER_H
