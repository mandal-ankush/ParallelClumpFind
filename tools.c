#include <stdarg.h>
#include "ClumpFind.h"

/* Print a message and stop all processes */
void Fatal(const char *fmt, ...)
{
  va_list args;
  va_start(args, fmt);
  fprintf(stderr, "ClumpFind error: ");
  vfprintf(stderr, fmt, args);
  fprintf(stderr, "\n");
  va_end(args);
  fflush(stderr);
  MPI_Abort(MPI_COMM_WORLD, 1);
  exit(1);
}

void *SafeMalloc(size_t size)
{
  void *p = malloc(size > 0 ? size : 1);
  if (p == NULL) Fatal("out of memory (%zu bytes)", size);
  return p;
}

void *SafeRealloc(void *old, size_t size)
{
  void *p = realloc(old, size > 0 ? size : 1);
  if (p == NULL) Fatal("out of memory (%zu bytes)", size);
  return p;
}
