#include "ClumpFind.h"

/* ---------------------------------------------------------------------------
   Raw clumps, following the FellWalker idea (Berry 2015).

   From every cell above the threshold, a walk follows the steepest path
   uphill. At a local peak it jumps to the highest cell within CLUMP_JUMP
   cells, if that one is higher, and walks on. All cells whose walks end at
   the same peak form one raw clump.

   The next step of a walk depends only on the density around the cell, so it
   is the same for any domain decomposition. A walk that leaves the local
   domain ends in a ghost cell and takes over the label that the neighboring
   process finds for that cell.
   ------------------------------------------------------------------------ */

/* Steepest way up among the 26 neighbors */
static Cell GradientCheck(double ***d, int i, int j, int k)
{
  int i1, j1, k1;
  Cell best = {0, 0, 0, -HUGE_VAL};

  for (k1=-1; k1<=1; k1++){
    for (j1=-1; j1<=1; j1++){
      for (i1=-1; i1<=1; i1++){
        if (i1 == 0 && j1 == 0 && k1 == 0) continue;
        double g = (d[k+k1][j+j1][i+i1] - d[k][j][i])/sqrt(i1*i1 + j1*j1 + k1*k1);
        if (g > best.grad){
          best.grad = g;
          best.i = i1;  best.j = j1;  best.k = k1;
        }
      }
    }
  }
  return best;
}

/* Highest cell within CLUMP_JUMP cells */
static Cell LargeSearch(double ***d, Mask ***mask, int i, int j, int k)
{
  int i1, j1, k1;
  Cell best = {0, 0, 0, -HUGE_VAL};

  for (k1=-CLUMP_JUMP; k1<=CLUMP_JUMP; k1++){
    for (j1=-CLUMP_JUMP; j1<=CLUMP_JUMP; j1++){
      for (i1=-CLUMP_JUMP; i1<=CLUMP_JUMP; i1++){
        if (i1 == 0 && j1 == 0 && k1 == 0) continue;
        if (!mask[k+k1][j+j1][i+i1]) continue;
        double g = d[k+k1][j+j1][i+i1] - d[k][j][i];
        if (g > best.grad){
          best.grad = g;
          best.i = i1;  best.j = j1;  best.k = k1;
        }
      }
    }
  }
  return best;
}

/* Is there no other cell above the threshold next to this one? */
static int CheckIsolated(double ***d, double d_th, int i, int j, int k)
{
  int i1, j1, k1;
  for (k1=-1; k1<=1; k1++){
    for (j1=-1; j1<=1; j1++){
      for (i1=-1; i1<=1; i1++){
        if (i1 == 0 && j1 == 0 && k1 == 0) continue;
        if (d[k+k1][j+j1][i+i1] >= d_th) return NO;
      }
    }
  }
  return YES;
}

/* Returns, for each cell, the global index of the peak where its walk ends */
int64_t ***FindRawClumps(double ***rho, double d_th, Grid *grid)
{
  int i, j, k;
  size_t n, ntot = (size_t) NX1_TOT*NX2_TOT*NX3_TOT;

  Mask    ***mask  = ARRAY_3D(NX3_TOT, NX2_TOT, NX1_TOT, Mask);
  int64_t ***label = ARRAY_3D(NX3_TOT, NX2_TOT, NX1_TOT, int64_t);
  size_t  ***next  = ARRAY_3D(NX3_TOT, NX2_TOT, NX1_TOT, size_t);

  size_t  *step = next[0][0];
  int64_t *lab  = label[0][0];

  /* -- 1. cells that belong to a clump: dense and not isolated -- */

  for (n=0; n<ntot; n++){
    mask[0][0][n] = NO;
    lab[n]  = BACKGROUND;
    step[n] = n;             /* walks stop at peaks and in ghost cells */
  }
  DOM_LOOP(k,j,i){
    if (rho[k][j][i] >= d_th && !CheckIsolated(rho, d_th, i, j, k)){
      mask[k][j][i]  = YES;
      label[k][j][i] = UNRESOLVED;
    }
  }
  BoundaryExchange(grid, MPI_SIGNED_CHAR, mask[0][0]);

  /* -- 2. next step of the walk from each cell -- */

  DOM_LOOP(k,j,i){
    if (!mask[k][j][i]) continue;

    Cell to = GradientCheck(rho, i, j, k);
    if (to.grad <= 0) to = LargeSearch(rho, mask, i, j, k);

    if (to.grad > 0){
      next[k][j][i] = &next[k+to.k][j+to.j][i+to.i] - step;
    }else{
      /* a peak: label it with its global index */
      int64_t kg = k - KBEG + grid->bound_beg[KDIR];
      int64_t jg = j - JBEG + grid->bound_beg[JDIR];
      int64_t ig = i - IBEG + grid->bound_beg[IDIR];
      label[k][j][i] = (kg*NX2_GLOB + jg)*NX1_GLOB + ig;
    }
  }

  /* -- 3. follow each walk to its end, then let all its cells point there -- */

  DOM_LOOP(k,j,i){
    size_t end, cell, tmp;
    if (!mask[k][j][i]) continue;

    end = &next[k][j][i] - step;
    while (step[end] != end) end = step[end];

    cell = &next[k][j][i] - step;
    while (step[cell] != end){
      tmp = step[cell];
      step[cell] = end;
      cell = tmp;
    }
  }

  /* -- 4. pass the labels down the walks, across process boundaries.
           Each round follows the walks through one more process. -- */

  int64_t left;
  do{
    left = 0;
    DOM_LOOP(k,j,i){
      if (label[k][j][i] == UNRESOLVED){
        int64_t end_label = lab[next[k][j][i]];
        if (end_label >= 0) label[k][j][i] = end_label;
        else left++;
      }
    }
    MPI_Allreduce(MPI_IN_PLACE, &left, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
    BoundaryExchange(grid, MPI_INT64_T, lab);
  }while (left > 0);

  FreeArray3D((void ***) mask);
  FreeArray3D((void ***) next);
  return label;
}
