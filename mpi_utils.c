#include "ClumpFind.h"

static void Decompose1D(int n, int nproc, int rank, int *beg, int *end)
{
  int nlocal  = n / nproc;
  int deficit = n % nproc;

  *beg = nlocal*rank + MIN(rank, deficit);
  *end = *beg + nlocal - 1 + (rank < deficit ? 1 : 0);
}

void Decompose3D(Grid *grid)
{
  int n;
  for (n=0; n<3; n++){
    Decompose1D(grid->np_glob[n], grid->dims[n], grid->coord[n],
                &grid->bound_beg[n], &grid->bound_end[n]);
  }
}

/* Fill the ghost zones from the neighboring processes. The directions are
   exchanged one after the other, including ghost cells, so that edges and
   corners are filled too. */
void BoundaryExchange(Grid *grid, MPI_Datatype datatype, void *array)
{
  char *buf = (char *) array;
  int  *tot = grid->np_tot;
  int  gp   = grid->ngh;
  int  nd, type_size;

  MPI_Type_size(datatype, &type_size);

  int    count[3]  = {tot[1]*tot[2], tot[2], 1};
  size_t stride[3] = {1, tot[0], (size_t) tot[0]*tot[1]};  /* one cell along nd */

  for (nd=0; nd<3; nd++){
    if (grid->dims[nd] == 1) continue;

    size_t cell = stride[nd]*type_size;
    char *send_l = buf + cell*grid->beg[nd];
    char *recv_r = buf + cell*(grid->end[nd]+1);
    char *send_r = buf + cell*(grid->end[nd]-gp+1);
    char *recv_l = buf;

    MPI_Datatype slab;
    MPI_Type_vector(count[nd], gp*stride[nd], tot[nd]*stride[nd], datatype, &slab);
    MPI_Type_commit(&slab);

    MPI_Sendrecv(send_l, 1, slab, grid->lneib[nd], 2*nd,
                 recv_r, 1, slab, grid->rneib[nd], 2*nd, grid->comm, MPI_STATUS_IGNORE);
    MPI_Sendrecv(send_r, 1, slab, grid->rneib[nd], 2*nd+1,
                 recv_l, 1, slab, grid->lneib[nd], 2*nd+1, grid->comm, MPI_STATUS_IGNORE);

    MPI_Type_free(&slab);
  }
}

/* The part of the global grid that belongs to this process */
static MPI_Datatype FileBlock(Grid *grid, MPI_Datatype dtype)
{
  int bigsize[3] = {NX3_GLOB, NX2_GLOB, NX1_GLOB};
  int subsize[3] = {NX3, NX2, NX1};
  int starts[3]  = {grid->bound_beg[KDIR], grid->bound_beg[JDIR], grid->bound_beg[IDIR]};
  MPI_Datatype block;

  MPI_Type_create_subarray(3, bigsize, subsize, starts, MPI_ORDER_C, dtype, &block);
  MPI_Type_commit(&block);
  return block;
}

/* Each process reads its own block of the first variable */
void ReadBlock(const char *fname, double ***rho, Grid *grid)
{
  int i, j, k;
  size_t n = 0;
  MPI_File   fh;
  MPI_Offset size;
  MPI_Offset need = (MPI_Offset) NX1_GLOB*NX2_GLOB*NX3_GLOB*sizeof(float);

  if (MPI_File_open(grid->comm, fname, MPI_MODE_RDONLY, MPI_INFO_NULL, &fh) != MPI_SUCCESS){
    Fatal("can not open %s", fname);
  }
  MPI_File_get_size(fh, &size);
  if (size < need){
    Fatal("%s is too small: %lld bytes, but the grid needs %lld",
          fname, (long long) size, (long long) need);
  }

  float ***buf = ARRAY_3D(NX3, NX2, NX1, float);
  MPI_Datatype block = FileBlock(grid, MPI_FLOAT), row;
  MPI_Type_contiguous(NX1, MPI_FLOAT, &row);
  MPI_Type_commit(&row);

  MPI_File_set_view(fh, 0, MPI_FLOAT, block, "native", MPI_INFO_NULL);
  if (MPI_File_read_all(fh, buf[0][0], NX2*NX3, row, MPI_STATUS_IGNORE) != MPI_SUCCESS){
    Fatal("can not read %s", fname);
  }
  MPI_File_close(&fh);
  MPI_Type_free(&block);
  MPI_Type_free(&row);

  DOM_LOOP(k,j,i) rho[k][j][i] = (double) buf[0][0][n++];
  FreeArray3D((void ***) buf);
}

/* Each process writes its own block of the clump numbers */
void WriteBlock(const char *fname, int ***id, Grid *grid)
{
  int i, j, k;
  size_t n = 0;
  MPI_File fh;

  int ***buf = ARRAY_3D(NX3, NX2, NX1, int);
  DOM_LOOP(k,j,i) buf[0][0][n++] = id[k][j][i];

  if (MPI_File_open(grid->comm, fname, MPI_MODE_WRONLY|MPI_MODE_CREATE,
                    MPI_INFO_NULL, &fh) != MPI_SUCCESS){
    Fatal("can not open %s for writing", fname);
  }
  MPI_File_set_size(fh, 0);

  MPI_Datatype block = FileBlock(grid, MPI_INT), row;
  MPI_Type_contiguous(NX1, MPI_INT, &row);
  MPI_Type_commit(&row);
  MPI_File_set_view(fh, 0, MPI_INT, block, "native", MPI_INFO_NULL);
  if (MPI_File_write_all(fh, buf[0][0], NX2*NX3, row, MPI_STATUS_IGNORE) != MPI_SUCCESS){
    Fatal("can not write %s", fname);
  }
  MPI_File_close(&fh);
  MPI_Type_free(&block);
  MPI_Type_free(&row);
  FreeArray3D((void ***) buf);
}

/* Collect n elements from every process on all processes */
void *GatherAll(const void *loc, int64_t n, size_t size, int64_t *ntot)
{
  int p;
  int *count = (int *) SafeMalloc(g_nprocs*sizeof(int));
  int *displ = (int *) SafeMalloc(g_nprocs*sizeof(int));
  int64_t total = 0;

  MPI_Allreduce(&n, &total, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
  if (total > INT_MAX) Fatal("too many raw clumps; use a higher density threshold");

  int nloc = (int) n;
  MPI_Allgather(&nloc, 1, MPI_INT, count, 1, MPI_INT, MPI_COMM_WORLD);
  displ[0] = 0;
  for (p=1; p<g_nprocs; p++) displ[p] = displ[p-1] + count[p-1];

  MPI_Datatype type;
  MPI_Type_contiguous((int) size, MPI_BYTE, &type);
  MPI_Type_commit(&type);

  void *all = SafeMalloc(total*size);
  MPI_Allgatherv(loc, nloc, type, all, count, displ, type, MPI_COMM_WORLD);

  MPI_Type_free(&type);
  free(count);
  free(displ);
  *ntot = total;
  return all;
}
