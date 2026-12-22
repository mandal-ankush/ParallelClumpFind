#include "ClumpFind.h"

static void Usage(void)
{
  if (prank == 0){
    printf("Usage: mpirun -np N ./ClumpFind -nx NX -ny NY -nz NZ -snapshot S [options]\n\n"
           "  Reads data.SSSS.flt (32-bit floats, x varies fastest)\n\n"
           "  -dens_th X     density threshold                          [100]\n"
           "  -min_cell N    drop clumps with fewer cells               [64]\n"
           "  -saddle_th X   also merge if the saddle is denser than X  [off]\n"
           "  -nvar N        variables in the file; the first is used   [1]\n"
           "  -fout FILE     output file (32-bit integers)              [acc.SSSS.int]\n");
  }
  MPI_Finalize();
  exit(0);
}

static long ToInt(const char *opt, const char *s, long min)
{
  char *end;
  long v = strtol(s, &end, 10);
  if (*s == '\0' || *end != '\0' || v < min || v > INT_MAX){
    Fatal("%s needs an integer >= %ld, got '%s'", opt, min, s);
  }
  return v;
}

static double ToDouble(const char *opt, const char *s)
{
  char *end;
  double v = strtod(s, &end);
  if (*s == '\0' || *end != '\0' || isnan(v)) Fatal("%s needs a number, got '%s'", opt, s);
  return v;
}

void ParseCmdLineArgs(int argc, char *argv[], cmdLine *cmd)
{
  int i;

  cmd->nx = cmd->ny = cmd->nz = 0;
  cmd->nvar      = 1;
  cmd->snapshot  = -1;
  cmd->dens_th   = 100.;
  cmd->saddle_th = HUGE_VAL;
  cmd->min_cell  = 4*4*4;
  cmd->fout[0]   = '\0';

  if (argc < 2) Usage();

  for (i=1; i<argc; i++){
    const char *opt = argv[i];
    if (!strcmp(opt,"-h") || !strcmp(opt,"--help")) Usage();
    if (i+1 >= argc) Fatal("option %s needs a value", opt);
    const char *val = argv[++i];

    if      (!strcmp(opt,"-nx"))        cmd->nx        = ToInt(opt,val,1);
    else if (!strcmp(opt,"-ny"))        cmd->ny        = ToInt(opt,val,1);
    else if (!strcmp(opt,"-nz"))        cmd->nz        = ToInt(opt,val,1);
    else if (!strcmp(opt,"-nvar"))      cmd->nvar      = ToInt(opt,val,1);
    else if (!strcmp(opt,"-snapshot"))  cmd->snapshot  = ToInt(opt,val,0);
    else if (!strcmp(opt,"-min_cell"))  cmd->min_cell  = ToInt(opt,val,1);
    else if (!strcmp(opt,"-dens_th"))   cmd->dens_th   = ToDouble(opt,val);
    else if (!strcmp(opt,"-saddle_th")) cmd->saddle_th = ToDouble(opt,val);
    else if (!strcmp(opt,"-fout")){
      if (strlen(val) >= sizeof(cmd->fout)) Fatal("output file name is too long");
      strcpy(cmd->fout, val);
    }
    else Fatal("unknown option %s (try -h)", opt);
  }

  if (!cmd->nx || !cmd->ny || !cmd->nz || cmd->snapshot < 0){
    Fatal("-nx, -ny, -nz and -snapshot are required (try -h)");
  }
  if (cmd->fout[0] == '\0'){
    snprintf(cmd->fout, sizeof(cmd->fout), "acc.%04d.int", cmd->snapshot);
  }
}

void ShowConfig(cmdLine *cmd)
{
  if (prank != 0) return;
  printf("=====================================================\n");
  printf("  Number of processes                  = %d\n",g_nprocs);
  printf("  Grid (x, y, z)                       = %d x %d x %d\n",cmd->nx,cmd->ny,cmd->nz);
  printf("  Snapshot number of the datafile      = %d\n",cmd->snapshot);
  printf("  Density threshold for finding clumps = %.3e\n",cmd->dens_th);
  printf("  Minimum cells per clump              = %d\n",cmd->min_cell);
  if (cmd->saddle_th < HUGE_VAL){
    printf("  Always merge above saddle density    = %.3e\n",cmd->saddle_th);
  }
  printf("  Output file name                     = %s\n",cmd->fout);
  printf("=====================================================\n");
}
