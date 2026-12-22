/* ///////////////////////////////////////////////////////////////////// */
/*!
  \file
  \brief Check the solution and write it to disk.

  \authors A. Mandal (amandal@aip.de)
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "poisson.h"

/* ********************************************************************* */
void CheckSolution (Data *d, Grid *grid)
/*!
 * Print how well the potential satisfies the discrete Poisson equation,
 * \f[
 *    r = \nabla^2\Phi - 4\pi(\rho - \bar{\rho}),
 * \f]
 * (\f$\bar{\rho} = 0\f$ for isolated boundaries) relative to the norm of the
 * source and, if AnalyticPotential() is defined in init.c, the difference
 * from the analytic potential.
 *
 * \param [in]  d     pointer to the Data structure
 * \param [in]  grid  pointer to the Grid structure
 *
 * \return  This function has no return value.
 *********************************************************************** */
{
  int i, j, k;
  double r, src, phi, err;
  double ***u = d->Gpot, ***S = d->rho;
  double *x1 = grid->x[IDIR], *x2 = grid->x[JDIR], *x3 = grid->x[KDIR];
  double dx2 = POW2(grid->dx[IDIR][IBEG]);
  double dy2 = POW2(grid->dx[JDIR][JBEG]);
  double dz2 = POW2(grid->dx[KDIR][KBEG]);
  double ncell = (double)grid->np_int_glob[IDIR]*grid->np_int_glob[JDIR]*grid->np_int_glob[KDIR];
  double sum[5]  = {0., 0., 0., 0., 0.};
  double emax[2] = {0., 0.};
  double sT = 0., du = 0.;
  int    analytic = AnalyticPotential(&phi, x1[IBEG], x2[JBEG], x3[KBEG]);

  #if (GRAV_BOUNDARY == GRAV_PERIODIC)
    /* mean source; the potential is only defined up to a constant */
    for (k=KBEG; k<=KEND; k++){
      for (j=JBEG; j<=JEND; j++){
        for (i=IBEG; i<=IEND; i++){
          sT += S[k][j][i]/ncell;
          if (analytic){
            AnalyticPotential(&phi, x1[i], x2[j], x3[k]);
            du += (u[k][j][i] - phi)/ncell;
          }
        }
      }
    }
    #ifdef PARALLEL
      MPI_Allreduce(MPI_IN_PLACE, &sT, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &du, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    #endif
  #endif

  for (k=KBEG; k<=KEND; k++){
    for (j=JBEG; j<=JEND; j++){
      for (i=IBEG; i<=IEND; i++){
        src = 4.*CONST_PI*(S[k][j][i]-sT);
        r   = (u[k][j][i+1] - 2.*u[k][j][i] + u[k][j][i-1])/dx2
            + (u[k][j+1][i] - 2.*u[k][j][i] + u[k][j-1][i])/dy2
            + (u[k+1][j][i] - 2.*u[k][j][i] + u[k-1][j][i])/dz2 - src;
        sum[0] += r*r;
        sum[1] += src*src;
        if (analytic){
          AnalyticPotential(&phi, x1[i], x2[j], x3[k]);
          err      = u[k][j][i] - du - phi;
          sum[2]  += err*err;
          sum[3]  += phi*phi;
          emax[0]  = MAX(emax[0], fabs(err));
          emax[1]  = MAX(emax[1], fabs(phi));
        }
      }
    }
  }
  #ifdef PARALLEL
    MPI_Allreduce(MPI_IN_PLACE, sum,  5, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, emax, 2, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  #endif

  print ("> Relative residual (L2)       = %.6e\n", sqrt(sum[0]/sum[1]));
  if (analytic){
    print ("> Error, analytic solution: L2 = %.6e, max = %.6e\n",
           sqrt(sum[2]/sum[3]), emax[0]/emax[1]);
  }
}

/* ********************************************************************* */
void WriteArray (char *fname, double ***a, Grid *grid)
/*!
 * Write the interior cells of an array in a binary file (double precision,
 * x1 varies fastest). The file does not depend on the number of processors.
 *
 * \param [in]  fname  name of the file
 * \param [in]  a      3D array
 * \param [in]  grid   pointer to the Grid structure
 *
 * \return  This function has no return value.
 *********************************************************************** */
{
  #ifdef PARALLEL
    int gsize[3] = {grid->np_int_glob[KDIR], grid->np_int_glob[JDIR], grid->np_int_glob[IDIR]};
    int lsize[3] = {NX3, NX2, NX1};
    int tsize[3] = {NX3_TOT, NX2_TOT, NX1_TOT};
    int gstart[3], lstart[3], n;
    MPI_Datatype file_type, mem_type;
    MPI_File fh;

    for (n=0; n<3; n++){
      gstart[n] = grid->beg[2-n] - grid->gbeg[2-n];
      lstart[n] = grid->lbeg[2-n];
    }
    MPI_Type_create_subarray(3, gsize, lsize, gstart, MPI_ORDER_C, MPI_DOUBLE, &file_type);
    MPI_Type_create_subarray(3, tsize, lsize, lstart, MPI_ORDER_C, MPI_DOUBLE, &mem_type);
    MPI_Type_commit(&file_type);
    MPI_Type_commit(&mem_type);

    if (MPI_File_open(MPI_COMM_WORLD, fname, MPI_MODE_CREATE | MPI_MODE_WRONLY,
                      MPI_INFO_NULL, &fh) != MPI_SUCCESS){
      SolverError (TRUE, "WriteArray(): can not open the output file");
    }
    MPI_File_set_size(fh, 0);
    MPI_File_set_view(fh, 0, MPI_DOUBLE, file_type, "native", MPI_INFO_NULL);
    MPI_File_write_all(fh, a[0][0], 1, mem_type, MPI_STATUS_IGNORE);
    MPI_File_close(&fh);
    MPI_Type_free(&file_type);
    MPI_Type_free(&mem_type);
  #else
    int j, k;
    FILE *fp = fopen(fname, "wb");

    SolverError (fp == NULL, "WriteArray(): can not open the output file");
    for (k=KBEG; k<=KEND; k++){
      for (j=JBEG; j<=JEND; j++) fwrite (a[k][j] + IBEG, sizeof(double), NX1, fp);
    }
    fclose(fp);
  #endif
}
