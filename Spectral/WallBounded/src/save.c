#include <errno.h> // errno, EEXIST
#include <stdbool.h> // false
#include <stdio.h> // snprintf
#include <string.h> // strlen
#include <sys/stat.h> // S_IRWXU, S_IRWXG, S_IRWXO
#include "memory.h"
#include "./save.h"
#include "./save/snpyio.h"

#define MAX_FILE_NAME_LENGTH 128
#define ROOT_DIRECTORY "output/save/"

static const char numpy_dtype_double[] = "'<f8'";
static const char numpy_dtype_size_t[] = "'<u8'";

static int concat_dir_name(
    const size_t index,
    char ** const dir_name
) {
  const char prefix[] = ROOT_DIRECTORY;
  const int ndigits = 10;
  const int nchars = strlen(prefix) + ndigits + 1;
  *dir_name = memory_alloc(nchars, sizeof(char));
  (*dir_name)[nchars - 1] = '\0';
  if (nchars - 1 != snprintf(*dir_name, nchars, "%s%0*zu", prefix, ndigits, index)) {
    goto abort;
  }
  return 0;
abort:
  return 1;
}

static int create_directory(
    const char dir_name[]
) {
  errno = 0;
  if (0 != mkdir(dir_name, S_IRWXU | S_IRWXG | S_IRWXO)) {
    // treat EEXIST as expected to override present files
    if (EEXIST != errno) {
      perror(dir_name);
      goto abort;
    }
  }
  return 0;
abort:
  return 1;
}

static int write_npy_file(
    const char dir_name[],
    const char dset_name[],
    const size_t ndims,
    const size_t * shape,
    const char dtype[],
    const size_t size,
    const void * data
){
  int error_code = 0;
  char file_name[MAX_FILE_NAME_LENGTH] = {"\0"};
  const int written = snprintf(
      file_name,
      sizeof(file_name),
      "%s/%s.npy",
      dir_name,
      dset_name
  );
  if (written < 0 || sizeof(file_name) <= (size_t)written) {
    return 1;
  }
  errno = 0;
  FILE * const fp = fopen(file_name, "w");
  if (NULL == fp) {
    perror(file_name);
    error_code = 1;
    goto abort;
  }
  // write npy header
  size_t header_size = 0;
  if (0 != snpyio_w_header(ndims, shape, dtype, false, fp, &header_size)) {
    error_code = 1;
    goto abort;
  }
  // append main data
  size_t nitems = 1;
  for (size_t dim = 0; dim < ndims; dim++) {
    nitems *= shape[dim];
  }
  if (nitems != fwrite(data, size, nitems, fp)) {
    error_code = 1;
    goto abort;
  }
abort:
  if (NULL != fp) {
    fclose(fp);
  }
  return error_code;
}

int save(
    const size_t index,
    const size_t step,
    const double time,
    const size_t (* const spec_nitems)[NDIMS],
    const double * const spec_temperature,
    const double * const spec_streamfunction
) {
  int error_code = 0;
  char * dir_name = NULL;
  if (0 != concat_dir_name(index, &dir_name)) {
    error_code = 1;
    goto abort;
  }
  if (0 != create_directory(dir_name)) {
    error_code = 1;
    goto abort;
  }
  write_npy_file(
      dir_name,
      "step",
      0,
      NULL,
      numpy_dtype_size_t,
      sizeof(size_t),
      &step
  );
  write_npy_file(
      dir_name,
      "time",
      0,
      NULL,
      numpy_dtype_double,
      sizeof(double),
      &time
  );
  const size_t array_size[NDIMS] = {
    (*spec_nitems)[0],
    (*spec_nitems)[1],
  };
  write_npy_file(
      dir_name,
      "temperature",
      NDIMS,
      array_size,
      numpy_dtype_double,
      sizeof(double),
      spec_temperature
  );
  write_npy_file(
      dir_name,
      "streamfunction",
      NDIMS,
      array_size,
      numpy_dtype_double,
      sizeof(double),
      spec_streamfunction
  );
abort:
  memory_free(dir_name);
  return error_code;
}

