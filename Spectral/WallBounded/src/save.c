#include <errno.h> // errno, EEXIST
#include <stdbool.h> // false
#include <stdio.h> // snprintf
#include <sys/stat.h> // S_IRWXU, S_IRWXG, S_IRWXO
#include "./save.h"
#include "./save/snpyio.h"

#define ROOT_DIRECTORY "output/save/"

#define MAX_DIRECTORY_NAME_LENGTH 64
#define MAX_FILE_NAME_LENGTH 128

static const char numpy_dtype_double[] = "'<f8'";
static const char numpy_dtype_size_t[] = "'<u8'";

static int set_directory_name(
    const size_t index,
    char * const directory_name
) {
  const int written = snprintf(
      directory_name,
      MAX_DIRECTORY_NAME_LENGTH,
      ROOT_DIRECTORY "%010zu",
      index
  );
  if (written < 0 || MAX_DIRECTORY_NAME_LENGTH <= (size_t)written) {
    return 1;
  }
  return 0;
}

static int create_directory(
    const char directory_name[]
) {
  errno = 0;
  if (0 != mkdir(directory_name, S_IRWXU | S_IRWXG | S_IRWXO)) {
    // treat EEXIST as expected to override present files
    if (EEXIST != errno) {
      perror(directory_name);
      return 1;
    }
  }
  return 0;
}

static int write_npy_file(
    const char directory_name[],
    const char dataset_name[],
    const size_t ndims,
    const size_t * shape,
    const char dtype[],
    const size_t size,
    const void * data
) {
  int error_code = 0;
  char file_name[MAX_FILE_NAME_LENGTH] = {'\0'};
  const int written = snprintf(
      file_name,
      MAX_FILE_NAME_LENGTH,
      "%s/%s.npy",
      directory_name,
      dataset_name
  );
  if (written < 0 || MAX_FILE_NAME_LENGTH <= (size_t)written) {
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
  char directory_name[MAX_DIRECTORY_NAME_LENGTH] = {'\0'};
  if (0 != set_directory_name(index, directory_name)) {
    return 1;
  }
  if (0 != create_directory(directory_name)) {
    return 1;
  }
  write_npy_file(
      directory_name,
      "step",
      0,
      NULL,
      numpy_dtype_size_t,
      sizeof(size_t),
      &step
  );
  write_npy_file(
      directory_name,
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
      directory_name,
      "temperature",
      NDIMS,
      array_size,
      numpy_dtype_double,
      sizeof(double),
      spec_temperature
  );
  write_npy_file(
      directory_name,
      "streamfunction",
      NDIMS,
      array_size,
      numpy_dtype_double,
      sizeof(double),
      spec_streamfunction
  );
  return 0;
}

