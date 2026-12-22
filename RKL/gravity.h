/* ///////////////////////////////////////////////////////////////////// */
/*!
  \file
  \brief Gravity module header file.

  \authors A. Mandal (amandal@aip.de)
*/
/* ///////////////////////////////////////////////////////////////////// */
/* Contains basic macros definitions, structures and functions declarations
   used by the Poisson solver. */

#define STAT 0
#define ACC  1

#define GRAV_ISOLATED 0
#define GRAV_PERIODIC 1

#ifndef S_TYPE
  #define S_TYPE ACC
#endif

#ifndef GRAV_BOUNDARY
  #define GRAV_BOUNDARY GRAV_ISOLATED
#endif

#ifndef SHOW_POISSON_NORM
  #define SHOW_POISSON_NORM  NO
#endif

#ifndef POISSON_EPS
  #define POISSON_EPS  1e-8
#endif

#ifdef PARALLEL
typedef struct Xchg_{
  MPI_Datatype type_lr[3];
  MPI_Datatype type_rl[3];

  int tag1[3];
  int tag2[3];

  int sendb1[3];
  int sendb2[3];
  int recvb1[3];
  int recvb2[3];

}Xchg;
#endif

typedef struct MGGrid_
{
  int    np_int_glob[3];
  int    np_tot_glob[3];
  int    np_int[3];
  int    np_tot[3];
  double *x[3];
  double *xl[3];
  double *xr[3];

  double *dx[3];
  double *dxp[3];
  double *dxm[3];

  double dxmin[3];
  double dlmin;

  double dxbeg_root[3];
  double dxend_root[3];
  double xcbeg_root[3];
  double xcend_root[3];

  double ***dV;

  double *x_glob[3];
  double *xl_glob[3];
  double *xr_glob[3];
  double *dx_glob[3];
  
  int gp;
  int ngh[3];
  int level;

  int gbeg[3];        /**< Global start index for the global array. */
  int gend[3];        /**< Global end   index for the global array. */
  int beg[3];         /**< Global start index for the local array. */
  int end[3];         /**< Global end   index for the local array. */
  int lbeg[3];        /**< Local start  index for the local array. */
  int lend[3];        /**< Local end    index for the local array. */

  int lbound[3];
  int rbound[3];

  int nproc[3];
  int coord[3];
  int uniform;

#ifdef PARALLEL
  int rank;
  int *l_nbr;
  int *r_nbr;
  MPI_Comm comm;
  MPI_Comm cartcomm;

  // structures for boundary exchange for DOUBLE, INT datatype
  Xchg double_estruct2d;
  Xchg double_estruct3d;
  
  Xchg int_estruct2d;
  Xchg int_estruct3d;
#endif
} MGGrid;

typedef struct MGData_
{
  MGGrid  *base_grid;
}MGData;

/*! Data passed to the solver */
typedef struct Data_
{
  double ***rho;    /**< Source (density) */
  double ***Gpot;   /**< Gravitational potential */
  MGData *mg;       /**< Data of the Poisson solver */
} Data;

/* function declaration for gravity_utils.c*/
void   InitializeGravitySolver(Data *d, Grid *grid);
void   FinalizeGravitySolver(Data *d);
double CalculateMeanSource(double ***, MGGrid *);

/* function declaration for mg_grid.c */
void MakeSingleGrid(MGGrid *, Grid *);
void FreeMGGrid(MGGrid *);

/* function declaration for sg_boundary.c */
void   UpdateBoundary(double ***, double ***, MGGrid *);
void   FillGhostSingleGrid(double ***, MGGrid *);

/* functions declaration for singlegrid.c */
void   SingleGridSolver(double ***, double ***, Grid *, MGGrid *, double);

/* function declation for poisson_solvers.c*/
void   UpdatePeriodicBoundary(double ***, int [], MGGrid *);
void   calRHS3D(double ***, double ***, double, double ***, MGGrid *);
double RKL3D(double ***, double ***, double ***, double ***, double ***, double ***, double, int, MGGrid *);

/* function declaration for lp.c */
long long factorial(int);
long long double_factorial(int);
double    calLegPolyL(int, double);
double    P_mm(int, double);
double    calassocLegPolyLM(int, int, double, double, double);

/* function declaration for multipole.c*/
void   UpdateMultipoleBoundary(double ***, double ***, MGGrid *);
void   CalculateCOM(double ***, MGGrid *, double *, double *, double *);
void   CalculateMoments(double ***, MGGrid *, int, double, double, double, double *, double *);
void   update_x3(double ***, MGGrid *, int, double, double, double, double *, double *);
void   update_x2(double ***, MGGrid *, int, double, double, double, double *, double *);
void   update_x1(double ***, MGGrid *, int, double, double, double, double *, double *);

/* function declaration for rkl_utils.c */
void   maximum(double [], double [], double *, int);
int    argmin(int *, int);
double Pl(int, double);
double eigen_value3D(int, int, int, int, int, int, double, double, double);
int    s_optimal_k3D(int, int, int, int, int, int, double, double, double);
int    s_optimal3D(int, int, int, double, double, double, double);
int    *s_array3D(int, int, int, double, double, double);

/* function declaration for mpi_utils.c*/
#ifdef PARALLEL
void InitXchg(MGGrid *grid, Xchg *itype, MPI_Datatype datatype, int ndim);
void BExchange3D(char *, MPI_Datatype, MGGrid *);
void CoordinateExchange(MGGrid *, double **);
#endif
