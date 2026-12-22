/* ////////////////////////////////////////////// */
/*!
  \file
  \brief Runge-Kutta-Legendre (RKL) solver for gravity.

  \authors A. Mandal
  \date    December, 2022

*/
/* //////////////////////////////////////////// */
#include "poisson.h"

/* *************************************************************** */
void UpdatePeriodicBoundary(double ***u, int par_dim[], MGGrid *grd)
/*!
 * Apply periodic boundary conditions to \c u by copying the interior
 * values into the ghost zones, along the directions that are not
 * decomposed among processors (decomposed directions are filled by the
 * parallel exchange).
 *
 * \param [in,out] u        3D array defined on the MGGrid
 * \param [in]     par_dim  flags: 1 if the direction is decomposed
 * \param [in]     grd      pointer to the MGGrid structure
 *
 * \return  This function has no return value.
 *********************************************************************** */
{
  int i,j,k;
  int nx, ny, nz;
  
  nx = grd->np_int[IDIR];
  ny = grd->np_int[JDIR];
  nz = grd->np_int[KDIR];
  
  int gp = grd->gp;
  
  int ibeg = grd->lbeg[IDIR], iend = grd->lend[IDIR];
  int jbeg = grd->lbeg[JDIR], jend = grd->lend[JDIR];
  int kbeg = grd->lbeg[KDIR], kend = grd->lend[KDIR];
  
  if (par_dim[IDIR] == 0){
    for (k=kbeg; k<=kend; k++){
      for (j=jbeg; j<=jend; j++){
        for (i=0; i<gp; i++)            u[k][j][i] = u[k][j][i+nx];
        for (i=iend+1; i<=iend+gp; i++) u[k][j][i] = u[k][j][i-nx]; 
      }
    }
  }
  if (par_dim[JDIR] == 0){
    for (k=kbeg; k<=kend; k++){
      for (i=ibeg; i<=iend; i++){
        for (j=0; j<gp; j++)            u[k][j][i] = u[k][j+ny][i];
        for (j=jend+1; j<=jend+gp; j++) u[k][j][i] = u[k][j-ny][i];
      }
    }
  }
  if (par_dim[KDIR] == 0){
    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){
        for (k=0; k<gp; k++)            u[k][j][i] = u[k+nz][j][i];
        for (k=kend+1; k<=kend+gp; k++) u[k][j][i] = u[k-nz][j][i];
      }
    }
  }
}


/* *************************************************************** */
void calRHS3D(double ***u, double ***S, double sT,
              double ***rhs, MGGrid *grid)
/*!
 * Compute the residual operator
 * \f$ L(u) = \nabla^2 u - 4\pi(S-\bar{S}) \f$ with the standard 7-point
 * stencil on the interior cells.
 *
 * \param [in]  u     solution array
 * \param [in]  S     source array
 * \param [in]  sT    mean source
 * \param [out] rhs   array where L(u) is stored
 * \param [in]  grid  pointer to the MGGrid structure
 *
 * \return  This function has no return value.
 *********************************************************************** */
{
  int i, j, k;
  double dx, dy, dz;
  
  int ibeg = grid->lbeg[IDIR], iend = grid->lend[IDIR];
  int jbeg = grid->lbeg[JDIR], jend = grid->lend[JDIR];
  int kbeg = grid->lbeg[KDIR], kend = grid->lend[KDIR];
  
  dx = grid->dx[IDIR][ibeg];
  dy = grid->dx[JDIR][jbeg];
  dz = grid->dx[KDIR][kbeg];
  
  double dx2 = dx*dx;
  double dy2 = dy*dy;
  double dz2 = dz*dz;
  
  for (k=kbeg; k<=kend; k++){
    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){ 
        rhs[k][j][i] = (u[k][j][i+1] + u[k][j][i-1] -2.*u[k][j][i])/(dx2)  
                     + (u[k][j+1][i] + u[k][j-1][i] -2.*u[k][j][i])/(dy2) 
                     + (u[k+1][j][i] + u[k-1][j][i] -2.*u[k][j][i])/(dz2) 
                     - 4.*CONST_PI*(S[k][j][i]-sT);
      }
    }
  }
}


/* *************************************************************** */
double RKL3D(double ***u, double ***Y_m1, double ***Y_m2,
             double ***MY_0, double ***MY_m1, double ***S,
             double sT, int s_RKL, MGGrid *grid)
/*!
 * Perform one Runge-Kutta-Legendre super step with \c s_RKL stages for the
 * pseudo-time diffusion equation \f$\partial_t u = L(u)\f$ (see
 * calRHS3D()), whose steady state is the solution of the Poisson equation.
 *
 * \param [in,out] u      solution array
 * \param [out]    Y_m1   work array (stage j-1)
 * \param [out]    Y_m2   work array (stage j-2)
 * \param [out]    MY_0   work array, L(u) at the beginning of the step
 * \param [out]    MY_m1  work array, L(Y_m1)
 * \param [in]     S      source array
 * \param [in]     sT     mean source
 * \param [in]     s_RKL  number of RKL stages
 * \param [in]     grid   pointer to the MGGrid structure
 *
 * \return  The maximum relative change of the solution.
 *********************************************************************** */
{
  int i, j, k, m, nx, ny, nz;
  double mu_m, nu_m, mu_tilde_m, w1;
  double inv_dt, dt_par, tau, Y, res;
  double dx, dy, dz, dx2, dy2, dz2;
  
  int ibeg = grid->lbeg[IDIR], iend = grid->lend[IDIR];
  int jbeg = grid->lbeg[JDIR], jend = grid->lend[JDIR];
  int kbeg = grid->lbeg[KDIR], kend = grid->lend[KDIR];
  
  dx = grid->dx[IDIR][ibeg];
  dy = grid->dx[JDIR][jbeg];
  dz = grid->dx[KDIR][kbeg];
  
  dx2 = dx*dx; 
  dy2 = dy*dy; 
  dz2 = dz*dz;

  int par_dim[3] = {0,0,0};
    
  DIM_EXPAND(par_dim[0] = grid->nproc[IDIR] > 1;  ,
              par_dim[1] = grid->nproc[JDIR] > 1;  ,
              par_dim[2] = grid->nproc[KDIR] > 1;)
  
  inv_dt = (1./dx2) + (1./dy2) + (1./dz2);
  
  dt_par = 0.99/(2.*inv_dt);              
  
  tau = dt_par*(s_RKL*s_RKL + s_RKL)/2.;
  w1=2./(s_RKL*s_RKL + s_RKL);
  
  #if (GRAV_BOUNDARY == GRAV_PERIODIC)
    UpdatePeriodicBoundary(u,par_dim,grid);
  #endif
  
  #ifdef PARALLEL
    BExchange3D((char *) u[0][0], MPI_DOUBLE, grid);
  #endif
  
  calRHS3D(u, S, sT, MY_0, grid);
  
  for (k=kbeg; k<=kend; k++){
    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){
        Y_m1[k][j][i] = Y_m2[k][j][i] = u[k][j][i];
        Y_m2[k][j][i] = Y_m1[k][j][i];
        Y_m1[k][j][i] = Y_m2[k][j][i] + w1*tau*MY_0[k][j][i];
      }
    }
  }
  
  for (m=2; m<=s_RKL; m++){    
    mu_m=(2.*m-1.)/m; 
    nu_m=-(m-1.)/m; 
    mu_tilde_m=w1*mu_m;
    
    #if (GRAV_BOUNDARY == GRAV_PERIODIC)
      UpdatePeriodicBoundary(Y_m1,par_dim,grid);
    #endif
    
    #ifdef PARALLEL
      BExchange3D((char *) Y_m1[0][0], MPI_DOUBLE, grid);
    #endif
    
    calRHS3D(Y_m1,S,sT,MY_m1,grid);
    
    for (k=kbeg; k<=kend; k++){  
      for (j=jbeg; j<=jend; j++){
        for (i=ibeg; i<=iend; i++){
          Y             = mu_m*Y_m1[k][j][i] + nu_m*Y_m2[k][j][i];
          Y_m2[k][j][i] = Y_m1[k][j][i];
          Y_m1[k][j][i] = Y + mu_tilde_m*tau*MY_m1[k][j][i];
        }
      }
    }    
  }
  res=0.0;
  
  for (k=kbeg; k<=kend; k++){
    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){
        res        = MAX(fabs(u[k][j][i]-Y_m1[k][j][i])/fabs(Y_m1[k][j][i]),res);
        u[k][j][i] = Y_m1[k][j][i];
      }
    }
  } 

  return res;
}
