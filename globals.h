#ifndef GLOBALS_H
#define GLOBALS_H

/* Declarations only; the variables are defined once, in globals.c */
extern int prank;
extern int g_nprocs;
extern int IBEG, IEND, JBEG, JEND, KBEG, KEND;
extern int NX1, NX2, NX3;                /* local cells, without ghosts */
extern int NX1_TOT, NX2_TOT, NX3_TOT;    /* local cells, with ghosts    */
extern int NX1_GLOB, NX2_GLOB, NX3_GLOB; /* cells of the whole grid     */

#endif
