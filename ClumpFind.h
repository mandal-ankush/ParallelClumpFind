#ifndef CLUMPFIND_H
#define CLUMPFIND_H

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
#include <limits.h>

#include "mpi.h"
#include "globals.h"

#define YES  1
#define NO   0

#define IDIR 0
#define JDIR 1
#define KDIR 2

/* When a walk reaches a local peak, it looks for a higher cell up to
   CLUMP_JUMP cells away. Ghost zones must be at least this wide. */
#define CLUMP_JUMP  3

/* Neighboring clumps are merged if
     peak ratio < MERGE_LOW_RATIO  and saddle > MERGE_LOW_SADDLE  * lower peak, or
     peak ratio > MERGE_HIGH_RATIO and saddle > MERGE_HIGH_SADDLE * lower peak,
   where peak ratio = lower peak / higher peak. */
#define MERGE_LOW_RATIO    0.5
#define MERGE_LOW_SADDLE   0.7
#define MERGE_HIGH_RATIO   0.8
#define MERGE_HIGH_SADDLE  0.8

/* Clumps that touch through fewer pairs of cells than this are not merged */
#define MIN_CONTACTS  2

/* Special values of a cell label; labels >= 0 are the global index of a peak */
#define BACKGROUND  -1
#define UNRESOLVED  -2

#define MAX(x,y) ((x)>(y) ? (x) : (y))
#define MIN(x,y) ((x)<(y) ? (x) : (y))

typedef signed char Mask;

typedef struct{
  int np[3];
  int np_tot[3];
  int np_glob[3];

  int beg[3];
  int end[3];

  int ngh;
  int bound_beg[3];
  int bound_end[3];

  int dims[3];
  int coord[3];
  int rank;
  int nproc;
  int lneib[3];
  int rneib[3];
  MPI_Comm comm;
}Grid;

typedef struct{
  double ***rho;
}Data;

typedef struct{
  int    nx;
  int    ny;
  int    nz;
  int    nvar;
  int    snapshot;
  double dens_th;
  double saddle_th;
  int    min_cell;
  char   fout[256];
}cmdLine;

typedef struct{
  int    i, j, k;     /* offset to the best neighbor */
  double grad;        /* gradient, or difference, towards it */
}Cell;

/* A raw clump: all cells whose walk ends at the same peak */
typedef struct{
  int64_t label;      /* global index of the peak cell */
  int64_t ncell;
  double  peak;
}Clump;

/* The contact between two raw clumps, with a < b */
typedef struct{
  int64_t a, b;
  int64_t ncontact;   /* pairs of touching cells */
  double  saddle;     /* highest value along the common boundary */
}Contact;

/* arrays.c */
char ***Array3D (int, int, int, size_t);
void FreeArray3D(void ***);
#define ARRAY_3D(nx,ny,nz,type)    (type  ***)Array3D(nx,ny,nz,sizeof(type))

/* tools.c */
void  Fatal(const char *, ...);
void *SafeMalloc(size_t);
void *SafeRealloc(void *, size_t);

/* read_command_line.c */
void ParseCmdLineArgs(int, char **, cmdLine *);
void ShowConfig(cmdLine *);

/* initialize.c */
void Initialize(Data *, Grid *, cmdLine *);

/* find_raw_clumps.c */
int64_t ***FindRawClumps(double ***, double, Grid *);

/* merge_clumps.c */
int MergeClumps(int64_t ***, double ***, cmdLine *, int ***);

/* mpi_utils.c */
void Decompose3D(Grid *);
void BoundaryExchange(Grid *, MPI_Datatype, void *);
void ReadBlock(const char *, double ***, Grid *);
void WriteBlock(const char *, int ***, Grid *);
void *GatherAll(const void *, int64_t, size_t, int64_t *);

#define IDOM_LOOP(i)  for ((i) = IBEG; (i) <= IEND; (i)++)
#define JDOM_LOOP(j)  for ((j) = JBEG; (j) <= JEND; (j)++)
#define KDOM_LOOP(k)  for ((k) = KBEG; (k) <= KEND; (k)++)

#define DOM_LOOP(k,j,i) KDOM_LOOP(k) JDOM_LOOP(j) IDOM_LOOP(i)

#endif
