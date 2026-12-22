#include "ClumpFind.h"

static void InitializeGrid(Grid *grid)
{
  int n;
  Decompose3D(grid);

  for (n=0; n<3; n++){
    grid->np[n]     = grid->bound_end[n] - grid->bound_beg[n] + 1;
    grid->beg[n]    = grid->ngh;
    grid->end[n]    = grid->ngh + grid->np[n] - 1;
    grid->np_tot[n] = grid->np[n] + 2*grid->ngh;

    /* ghost zones are filled from the direct neighbor only */
    if (grid->dims[n] > 1 && grid->np_glob[n]/grid->dims[n] < grid->ngh){
      Fatal("too many processes: each needs at least %d cells per direction", grid->ngh);
    }
  }

  NX1 = grid->np[IDIR];  NX1_TOT = grid->np_tot[IDIR];
  NX2 = grid->np[JDIR];  NX2_TOT = grid->np_tot[JDIR];
  NX3 = grid->np[KDIR];  NX3_TOT = grid->np_tot[KDIR];

  IBEG = grid->beg[IDIR];  IEND = grid->end[IDIR];
  JBEG = grid->beg[JDIR];  JEND = grid->end[JDIR];
  KBEG = grid->beg[KDIR];  KEND = grid->end[KDIR];
}

static void InitializeData(Data *d, Grid *grid, cmdLine *cmd)
{
  size_t n, ntot = (size_t) NX1_TOT*NX2_TOT*NX3_TOT;
  char file[64];

  d->rho = ARRAY_3D(NX3_TOT, NX2_TOT, NX1_TOT, double);

  /* ghost cells outside the domain are never part of a clump */
  for (n=0; n<ntot; n++) d->rho[0][0][n] = -HUGE_VAL;

  snprintf(file, sizeof(file), "data.%04d.flt", cmd->snapshot);
  ReadBlock(file, d->rho, grid);
  BoundaryExchange(grid, MPI_DOUBLE, d->rho[0][0]);
}

void Initialize(Data *d, Grid *grid, cmdLine *cmd)
{
  int n;
  int ndim = 3;
  int dims[3] = {0,0,0}, periods[3] = {0,0,0};
  int coord[3];

  /* MPI orders the directions as (z, y, x) */
  MPI_Dims_create(g_nprocs, ndim, dims);
  MPI_Cart_create(MPI_COMM_WORLD, ndim, dims, periods, 0, &grid->comm);
  MPI_Cart_get(grid->comm, ndim, dims, periods, coord);

  MPI_Cart_shift(grid->comm, 0, 1, &(grid->lneib[KDIR]), &(grid->rneib[KDIR]));
  MPI_Cart_shift(grid->comm, 1, 1, &(grid->lneib[JDIR]), &(grid->rneib[JDIR]));
  MPI_Cart_shift(grid->comm, 2, 1, &(grid->lneib[IDIR]), &(grid->rneib[IDIR]));

  grid->rank  = prank;
  grid->nproc = g_nprocs;
  grid->ngh   = CLUMP_JUMP;

  NX1_GLOB = grid->np_glob[IDIR] = cmd->nx;
  NX2_GLOB = grid->np_glob[JDIR] = cmd->ny;
  NX3_GLOB = grid->np_glob[KDIR] = cmd->nz;

  for (n=0; n<ndim; n++){
    grid->dims[n]  = dims[ndim-1-n];
    grid->coord[n] = coord[ndim-1-n];
  }

  InitializeGrid(grid);
  InitializeData(d, grid, cmd);
}
