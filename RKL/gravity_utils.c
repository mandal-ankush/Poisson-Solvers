/* ////////////////////////////////////////////// */
/*!
  \file
  \brief Utilities for gravity solver.

  \authors A. Mandal
  \date    December, 2022

*/
/* //////////////////////////////////////////// */

#include "poisson.h"

/* *************************************************************** */
void InitializeGravitySolver(Data *d, Grid *grid)
/*!
 * Initialize the gravity (Poisson) solver: build the base grid
 * (MakeSingleGrid()) and check that it is uniform.
 *
 * \param [in,out] d         pointer to the Data structure; d->mg is
 *                           allocated here
 * \param [in]     grid      pointer to the Grid structure
 *
 * \return  This function has no return value.
 *********************************************************************** */
{
  g_poisson_tol = POISSON_EPS;

  d->mg = (MGData *)malloc(sizeof(MGData));
  MGData *mg = d->mg;
  mg->base_grid = malloc(sizeof(MGGrid));
  MakeSingleGrid(mg->base_grid, grid);

  /* The RKL solver assumes a uniform Cartesian grid spacing */
  if (!mg->base_grid->uniform){
    print ("! InitializeGravitySolver(): the RKL solver requires a uniform grid.\n");
    QUIT_SOLVER(1);
  }
}

/* *************************************************************** */
void FinalizeGravitySolver(Data *d)
/*!
 * Free the memory allocated by InitializeGravitySolver().
 *
 * \param [in,out] d  pointer to the Data structure
 *
 * \return  This function has no return value.
 *********************************************************************** */
{
  MGData *mg = d->mg;

  FreeMGGrid(mg->base_grid);
  free(mg);
}

/* *************************************************************** */
double CalculateMeanSource(double ***S, MGGrid *grid)
/*!
 * Compute the volume-averaged value of the source term over the global
 * computational domain,
 * \f[
 *    \bar{S} = \frac{\sum S_{ijk}\,\Delta V_{ijk}}{\sum \Delta V_{ijk}} .
 * \f]
 * It is subtracted from the source for periodic boundary conditions, where
 * the Poisson equation has a solution only for a zero-mean source.
 *
 * \param [in] S     3D source array (indexed on the MGGrid)
 * \param [in] grid  pointer to the MGGrid structure
 *
 * \return  The mean value of the source (identical on all processors).
 *********************************************************************** */
{
  int    i,j,k;
  double dx, dy, dz;
  double s, vol;
  
  int ibeg = grid->lbeg[IDIR], iend = grid->lend[IDIR];
  int jbeg = grid->lbeg[JDIR], jend = grid->lend[JDIR];
  int kbeg = grid->lbeg[KDIR], kend = grid->lend[KDIR];
  
  double ***dvol = grid->dV;
  s = 0.;
  vol = 0.;
  
  for (k=kbeg; k<=kend; k++){
    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){
        s += S[k][j][i]*dvol[k][j][i];
        vol += dvol[k][j][i];
      }
    }
  }
  
  #ifdef PARALLEL
    MPI_Allreduce(MPI_IN_PLACE,&s,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE,&vol,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
  #endif
  
  return s/vol;
}
