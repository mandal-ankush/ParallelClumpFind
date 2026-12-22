#include "ClumpFind.h"

int main(int argc, char *argv[])
{
  Data data;
  Grid grid;
  cmdLine cmd;
  double t[4];

  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &prank);
  MPI_Comm_size(MPI_COMM_WORLD, &g_nprocs);

  ParseCmdLineArgs(argc, argv, &cmd);
  ShowConfig(&cmd);

  t[0] = MPI_Wtime();
  Initialize(&data, &grid, &cmd);
  MPI_Barrier(MPI_COMM_WORLD);

  t[1] = MPI_Wtime();
  int64_t ***label = FindRawClumps(data.rho, cmd.dens_th, &grid);
  int     ***id    = ARRAY_3D(NX3_TOT, NX2_TOT, NX1_TOT, int);
  int nclump = MergeClumps(label, data.rho, &cmd, id);
  MPI_Barrier(MPI_COMM_WORLD);

  t[2] = MPI_Wtime();
  WriteBlock(cmd.fout, id, &grid);
  t[3] = MPI_Wtime();

  if (prank == 0){
    printf("  Found %d clumps\n", nclump);
    printf("  Time: read %.3f s, find clumps %.3f s, write %.3f s\n",
           t[1]-t[0], t[2]-t[1], t[3]-t[2]);
  }

  FreeArray3D((void ***) label);
  FreeArray3D((void ***) id);
  FreeArray3D((void ***) data.rho);
  MPI_Comm_free(&grid.comm);
  MPI_Finalize();
  return 0;
}
