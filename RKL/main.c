/* ///////////////////////////////////////////////////////////////////// */
/*!
  \file
  \brief Solve the Poisson equation with the RKL method.

  \authors A. Mandal (amandal@aip.de)
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "poisson.h"

int    prank    = 0;
int    g_nprocs = 1;
int    IBEG, IEND, JBEG, JEND, KBEG, KEND;
int    NX1, NX2, NX3;
int    NX1_TOT, NX2_TOT, NX3_TOT;
double g_domBeg[3], g_domEnd[3];
double g_poisson_tol;
double g_usedMemory = 0.0;

/* ********************************************************************* */
int main (int argc, char *argv[])
/*!
 * Solve
 * \f[
 *    \nabla^2\Phi = 4\pi\rho
 * \f]
 * for the density assigned in init.c and write rho.dbl and phi.dbl.
 *********************************************************************** */
{
  int     i, j, k;
  double  time;
  cmdLine cmd;
  Grid    grid;
  Data    d;

  #ifdef PARALLEL
    MPI_Init (&argc, &argv);
    MPI_Comm_rank (MPI_COMM_WORLD, &prank);
    MPI_Comm_size (MPI_COMM_WORLD, &g_nprocs);
  #endif

  ReadSetup (argc, argv, &cmd);
  SetGrid (&cmd, &grid);

/* -- assign the density; the initial guess of the potential is zero -- */

  d.rho  = ARRAY_3D(NX3_TOT, NX2_TOT, NX1_TOT, double);
  d.Gpot = ARRAY_3D(NX3_TOT, NX2_TOT, NX1_TOT, double);
  ResetArray3D(d.rho,  NX3_TOT, NX2_TOT, NX1_TOT, double);
  ResetArray3D(d.Gpot, NX3_TOT, NX2_TOT, NX1_TOT, double);

  for (k=KBEG; k<=KEND; k++){
    for (j=JBEG; j<=JEND; j++){
      for (i=IBEG; i<=IEND; i++){
        Init (&d.rho[k][j][i], grid.x[IDIR][i], grid.x[JDIR][j], grid.x[KDIR][k]);
      }
    }
  }

/* -- solve -- */

  InitializeGravitySolver (&d, &grid);

  time = WallTime();
  SingleGridSolver (d.rho, d.Gpot, &grid, d.mg->base_grid, g_poisson_tol);
  time = WallTime() - time;

  print ("> Solver time                  = %.4f s\n", time);
  CheckSolution (&d, &grid);

  WriteArray ("rho.dbl", d.rho,  &grid);
  WriteArray ("phi.dbl", d.Gpot, &grid);

  FinalizeGravitySolver (&d);
  FreeArray3D((void ***) d.rho);
  FreeArray3D((void ***) d.Gpot);
  FreeGrid (&grid);

  #ifdef PARALLEL
    MPI_Finalize ();
  #endif
  return 0;
}
