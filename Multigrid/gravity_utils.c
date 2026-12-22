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
 * Initialize the gravity (Poisson) solver: check the multigrid configuration
 * and build the multigrid levels (MakeMGGrids(), InitMGLevels()).
 *
 * The number of multigrid levels can be fixed with MG_LEVEL_NUM; otherwise
 * it is computed by FindMaximumLevelNumber().
 *
 * \param [in,out] d         pointer to the Data structure; d->mg is
 *                           allocated here
 * \param [in]     grid      pointer to the Grid structure
 *
 * \return  This function has no return value.
 *********************************************************************** */
{
  int n_mg_levels, l;
  g_poisson_tol = POISSON_EPS;

  d->mg = (MGData *)malloc(sizeof(MGData));
  MGData *mg = d->mg;

  //check multigrid configuration,
  //i.e., np == power of 2 and nproc == power of 2
  CheckMultigridConfiguration(grid);

  #ifdef MG_LEVEL_NUM
    n_mg_levels = mg->mg_nlevel = MG_LEVEL_NUM;
  #else
    n_mg_levels = mg->mg_nlevel = FindMaximumLevelNumber(grid);
  #endif
  if (n_mg_levels < 2){
    print ("! InitializeGravitySolver(): at least 2 multigrid levels are needed. The\n");
    print ("  number of points on each processor must be even along all directions.\n");
    QUIT_SOLVER(1);
  }

  for (l=0; l<n_mg_levels; l++){
    mg->mg_grids[l]  = (MGGrid *)malloc(sizeof(MGGrid));
    mg->mg_levels[l] = (MGLevel *)malloc(sizeof(MGLevel));
  }
  MakeMGGrids(mg->mg_grids, mg->mg_nlevel, grid);
  InitMGLevels(mg->mg_levels, mg->mg_grids, mg->mg_nlevel);
}

/* *************************************************************** */
void FinalizeGravitySolver(Data *d)
/*!
 * Free the multigrid levels allocated by InitializeGravitySolver().
 *
 * \param [in,out] d  pointer to the Data structure
 *
 * \return  This function has no return value.
 *********************************************************************** */
{
  int l;
  MGData *mg = d->mg;
  for (l=0; l<mg->mg_nlevel; l++){
    FreeMGGrid(mg->mg_grids[l]);
    FreeMGLevel(mg->mg_levels[l]);
  }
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
