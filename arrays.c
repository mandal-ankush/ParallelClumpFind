#include "ClumpFind.h"

/* 3D array in one contiguous block, addressed as m[k][j][i] */
char ***Array3D (int nx, int ny, int nz, size_t dsize)
{
  int i, j;
  size_t n12 = (size_t) nx*ny;

  char ***m  = (char ***) SafeMalloc(nx*sizeof(char **));
  m[0]       = (char  **) SafeMalloc(n12*sizeof(char *));
  m[0][0]    = (char   *) SafeMalloc(n12*nz*dsize);

  for (i=0; i<nx; i++){
    m[i] = m[0] + (size_t) i*ny;
    for (j=0; j<ny; j++){
      m[i][j] = m[0][0] + ((size_t) i*ny + j)*nz*dsize;
    }
  }
  return m;
}

void FreeArray3D (void ***m)
{
  free(m[0][0]);
  free(m[0]);
  free(m);
}
