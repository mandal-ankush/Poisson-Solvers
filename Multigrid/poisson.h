/* ///////////////////////////////////////////////////////////////////// */
/*!
  \file
  \brief Main header file.

  \authors A. Mandal (amandal@aip.de)
*/
/* ///////////////////////////////////////////////////////////////////// */
#ifndef POISSON_H
#define POISSON_H

#include <stdio.h>
#include <stdlib.h>
#include <stdarg.h>
#include <string.h>
#include <math.h>
#include <time.h>

#ifdef PARALLEL
  #include <mpi.h>
#endif

#define YES        1
#define NO         0
#define TRUE       YES
#define FALSE      NO

#define DIMENSIONS  3

#include "definitions.h"

#define IDIR     0     /*   This sequence (0,1,2) should */
#define JDIR     1     /*   never be changed             */
#define KDIR     2     /*                                */

#define CONST_PI      3.14159265358979323846

#define POW2(x)   ((x)*(x))
#define MAX(a,b)  ( (a) >= (b) ? (a) : (b) ) 
#define MIN(a,b)  ( (a) <= (b) ? (a) : (b) ) 
#define DIM_EXPAND(a,b,c) a b c

#ifndef NGHOST
  #define NGHOST  2    /* Number of ghost zones */
#endif

#ifdef PARALLEL
  #define QUIT_SOLVER(e_code)   {MPI_Abort(MPI_COMM_WORLD, e_code); exit(e_code);}
#else
  #define QUIT_SOLVER(e_code)   exit(e_code);
#endif

/* ---- Allocation of arrays (arrays.c) ---- */

char     *Array1D (int, size_t);
char    **Array2D (int, int, size_t);
char   ***Array3D (int, int, int, size_t);
char  ****Array4D (int, int, int, int, size_t);
void  FreeArray1D (void *);
void  FreeArray2D (void **);
void  FreeArray3D (void ***);
void  FreeArray4D (void ****);

#define ARRAY_1D(nx,type)          (type    *)Array1D(nx,sizeof(type))
#define ARRAY_2D(nx,ny,type)       (type   **)Array2D(nx,ny,sizeof(type))
#define ARRAY_3D(nx,ny,nz,type)    (type  ***)Array3D(nx,ny,nz,sizeof(type))
#define ARRAY_4D(nx,ny,nz,nv,type) (type ****)Array4D(nx,ny,nz,nv,sizeof(type))

#define ResetArray1D(arr, nx, type)         ResetArray((void *) arr, nx, sizeof(type))
#define ResetArray2D(arr, nx, ny, type)     ResetArray((void *) arr[0], nx*ny, sizeof(type))
#define ResetArray3D(arr, nx, ny, nz, type) ResetArray((void *) arr[0][0], nx*ny*nz, sizeof(type));

/* ---- Grid ---- */

typedef struct Grid_{
  double *x[3], *x_glob[3];   /**< Cell geometrical central points. */
  double *xr[3], *xr_glob[3]; /**< Cell right interface. */
  double *xl[3], *xl_glob[3]; /**< Cell left interface. */
  double *dx[3], *dx_glob[3]; /**< Cell width.  */
  int np_tot_glob[3]; /**< Total number of points in the global domain
                        (boundaries included). */
  int np_int_glob[3]; /**< Total number of points in the global domain
                        (boundaries excluded). */
  int np_tot[3];      /**< Total number of points in the local domain
                           (boundaries included). */
  int np_int[3];      /**< Total number of points in the local domain
                           (boundaries excluded). */
  int nghost[3];      /**< Number of ghost zones. */
  int lbound[3];      /**< Different from zero when the processor touches the
                           leftmost physical boundary. */
  int rbound[3];      /**< Same as lbound, but for the right edge of the grid. */
  int gbeg[3];        /**< Global start index for the global array. */
  int gend[3];        /**< Global end   index for the global array. */
  int beg[3];         /**< Global start index for the local array. */
  int end[3];         /**< Global end   index for the local array. */
  int lbeg[3];        /**< Local start  index for the local array. */
  int lend[3];        /**< Local end    index for the local array. */
  int uniform[3];     /**< = 1 when the grid is uniform  */
  int nproc[3];       /**< number of processors for this grid. */
  int rank_coord[3];  /**< Parallel coordinate in a Cartesian topology. */
} Grid;

/*! Content of poisson.ini and of the command line */
typedef struct cmdLine_{
  char   ini_file[256];
  int    npoint[3];   /**< Global number of cells */
  double xbeg[3];     /**< Domain limits */
  double xend[3];
  int    procs[3];    /**< Parallel decomposition (0 = automatic) */
} cmdLine;

#include "gravity.h"

/* ---- Global variables (defined in main.c) ---- */

extern int    prank;
extern int    g_nprocs;
extern int    IBEG, IEND, JBEG, JEND, KBEG, KEND;
extern int    NX1, NX2, NX3;
extern int    NX1_TOT, NX2_TOT, NX3_TOT;
extern double g_domBeg[3], g_domEnd[3];
extern double g_poisson_tol;
extern double g_usedMemory;

/* ---- init.c ---- */

void Init (double *rho, double x1, double x2, double x3);
int  AnalyticPotential (double *phi, double x1, double x2, double x3);

/* ---- tools.c ---- */

void print    (const char *fmt, ...);
void printLog (const char *fmt, ...);
void SolverError (int, char *);
void ResetArray(void*, int, size_t);
double WallTime (void);

/* ---- setup.c ---- */

void ReadSetup (int, char **, cmdLine *);
void SetGrid (cmdLine *, Grid *);
void FreeGrid (Grid *);

/* ---- parallel.c ---- */

void SetDecomposition (cmdLine *, Grid *);
#ifdef PARALLEL
void GetComm (MPI_Comm *);
void GetCartComm (MPI_Comm *);
void GetNleft (int *);
void GetNright (int *);
#endif

/* ---- output.c ---- */

void CheckSolution (Data *, Grid *);
void WriteArray (char *, double ***, Grid *);

#endif
