/* ///////////////////////////////////////////////////////////////////// */
/*!
  \file
  \brief Create the grid used by the Poisson solver.

  \authors A. Mandal (amandal@aip.de)
  \date    July 2025
*/
/* ///////////////////////////////////////////////////////////////////// */

#include "poisson.h"

/* *************************************************************** */
void MakeSingleGrid(MGGrid *grid, Grid *grd)
/*!
 * Build the base (single) grid used by the Poisson solver. Both the global
 * grid (whole computational domain) and the local grid of the processor are
 * set, including ghost-cell coordinates, cell centres, spacings and volumes.
 *
 * \param [out] grid  pointer to the MGGrid structure to be filled
 * \param [in]  grd   pointer to the Grid structure
 *
 * \return  This function has no return value.
 *********************************************************************** */
{
  int i, j, k, idim;
  int gp = MAX(MAX(grd->nghost[0], grd->nghost[1]),grd->nghost[2]);
  double dxmin_loc, dxmin_glob, dlmin_loc, dlmin_glob;
  int ngh;
  double *xl, *xr, *x, *dx;
  int ibeg, iend;

  grid->gp = gp;

  dlmin_loc = 1e99;

  int uniform = 1;
  for (idim=0; idim<3; idim++){
    uniform *= grd->uniform[idim] == 1 ? 1:0;
  }
  grid->uniform = uniform;

  for (idim=0; idim<3; idim++){
    grid->lbound[idim] = grd->lbound[idim];
    grid->rbound[idim] = grd->rbound[idim];
    grid->nproc[idim]  = grd->nproc[idim];
    grid->coord[idim]  = grd->rank_coord[idim];

    #ifdef PARALLEL
    grid->rank = prank;

    GetComm(&(grid->comm));
    GetCartComm(&(grid->cartcomm));

    grid->l_nbr = ARRAY_1D(3, int);
    grid->r_nbr = ARRAY_1D(3, int);

    GetNleft(grid->l_nbr);
    GetNright(grid->r_nbr);
    #endif
  }

  for (idim=0; idim<3; idim++){
    ngh = grid->ngh[idim] = grd->nghost[idim];

    grid->np_int_glob[idim] = grd->np_int_glob[idim];
    grid->np_tot_glob[idim] = grid->np_int_glob[idim] + 2*ngh;

    grid->np_int[idim]    = grd->np_int[idim];
    grid->np_tot[idim]    = grid->np_int[idim] + 2*ngh;

    // local start and end index of local array
    grid->lbeg[idim]    = ngh;
    grid->lend[idim]    = ngh + grid->np_int[idim] - 1;

    // global start and end index of global array
    grid->gbeg[idim] = ngh;
    grid->gend[idim] = grid->gbeg[idim] + grid->np_int_glob[idim] - 1;

    // local start and end index of global array
    grid->beg[idim] = grd->beg[idim] - grd->gbeg[idim] + grid->gbeg[idim];
    grid->end[idim] = grid->beg[idim] + grid->np_tot[idim] - 1;

    // ===================== Global Grid =================================
    // First copy the global interior left/right interface values
    grid->xl_glob[idim] = ARRAY_1D(grid->np_tot_glob[idim], double);
    grid->xr_glob[idim] = ARRAY_1D(grid->np_tot_glob[idim], double);
    grid->x_glob[idim]  = ARRAY_1D(grid->np_tot_glob[idim], double);
    grid->dx_glob[idim] = ARRAY_1D(grid->np_tot_glob[idim], double);

    xl = grid->xl_glob[idim];
    xr = grid->xr_glob[idim];
    dx = grid->dx_glob[idim];
    x  = grid->x_glob[idim];

    ibeg = grid->gbeg[idim];
    iend = grid->gend[idim];

    for (i=ibeg; i<= iend; i++){
      xl[i] = grd->xl_glob[idim][i - ibeg + grd->gbeg[idim]];
      xr[i] = grd->xr_glob[idim][i - ibeg + grd->gbeg[idim]];
      dx[i] = xr[i] - xl[i];
    }

    // Now the boundary values
    for (i=0; i<ngh; i++){
      dx[i] = dx[ibeg];
      xl[i] = xl[ibeg] - (double)(ngh - i)*dx[ibeg];
      xr[i] = xl[i] + dx[ibeg];

      dx[iend+i+1] = dx[iend];
      xl[iend+i+1] = xl[iend] + (double)(i + 1)*dx[iend];
      xr[iend+i+1] = xl[iend] + (double)(i + 2)*dx[iend];
    }

    // Now calculate the cell centers
    for (i=0; i<grid->np_tot_glob[idim]; i++){
      x[i] = 0.5*(xl[i] + xr[i]);
    }

    // ===================== Local Grid =================================

    grid->x[idim]      = ARRAY_1D(grid->np_tot[idim], double);
    grid->xl[idim]     = ARRAY_1D(grid->np_tot[idim], double);
    grid->xr[idim]     = ARRAY_1D(grid->np_tot[idim], double);
    grid->dx[idim]     = ARRAY_1D(grid->np_tot[idim], double);

    xl = grid->xl[idim];
    xr = grid->xr[idim];
    dx = grid->dx[idim];

    ibeg = grid->lbeg[idim];
    iend = grid->lend[idim];

    // copy the left and right coordinates from the Grid structure
    // The rest will be calculated
    for (i=ibeg; i<=iend; i++){
      xl[i] = grd->xl[idim][i - ibeg + grd->lbeg[idim]];
      xr[i] = grd->xr[idim][i - ibeg + grd->lbeg[idim]];
      dx[i] = xr[i] - xl[i];
    }

    // Now boundary ponits if only it is a physical boundary,
    // For non-physical boundary, we perform boundary value exchange between procs

    if (grid->lbound[idim] != 0){
      for (i=0; i<ngh; i++){
        dx[i] = dx[ibeg];
        xl[i] = xl[ibeg] - (double)(ngh - i)*dx[ibeg];
        xr[i] = xl[i] + dx[ibeg];
      }
    }

    if (grid->rbound[idim] != 0){
      for (i=0; i<ngh; i++){
        dx[iend+i+1] = dx[iend];
        xl[iend+i+1] = xl[iend] + (double)(i + 1)*dx[iend];
        xr[iend+i+1] = xl[iend] + (double)(i + 2)*dx[iend];
      }
    }
  }

  #ifdef PARALLEL
  CoordinateExchange(grid, grid->xl);
  CoordinateExchange(grid, grid->xr);
  CoordinateExchange(grid, grid->dx);
  #endif

  dlmin_loc = 1e99;
  for (idim=0; idim<3; idim++){
    // Now calculate the cell centers
    ibeg = grid->lbeg[idim];
    iend = grid->lend[idim];
    ngh  = grid->ngh[idim];

    x   = grid->x[idim];
    xl  = grid->xl[idim];
    xr  = grid->xr[idim];

    for (i=0; i<grid->np_tot[idim]; i++){
      x[i] = 0.5*(xl[i] + xr[i]);
    }

    dxmin_loc = 1e99;
    /* if not uniform then calculate the forward and backward difference */
    if (!grid->uniform){
      grid->dxp[idim] = ARRAY_1D(grid->np_tot[idim], double);
      grid->dxm[idim] = ARRAY_1D(grid->np_tot[idim], double);

      for (i=ibeg; i<= iend; i++){
        grid->dxp[idim][i] = x[i+1] - x[i];
        grid->dxm[idim][i] = x[i] - x[i-1];
        dxmin_loc = MIN(dxmin_loc,
                        MIN(grid->dxp[idim][i],
                            grid->dxm[idim][i]));
      }

      dxmin_glob = dxmin_loc;
      #ifdef PARALLEL
      MPI_Allreduce(&dxmin_loc, &dxmin_glob, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
      #endif
      grid->dxmin[idim] = dxmin_glob;
      dlmin_loc = MIN(dlmin_loc, dxmin_glob);
    }
    dlmin_glob = dlmin_loc;
    #ifdef PARALLEL
    MPI_Allreduce(&dlmin_loc, &dlmin_glob, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
    #endif
    grid->dlmin = dlmin_glob;
  }

  grid->dV = ARRAY_3D(grid->np_tot[KDIR],
                      grid->np_tot[JDIR],
                      grid->np_tot[IDIR], double);

  for (k=0; k<grid->np_tot[KDIR]; k++){
    for (j=0; j<grid->np_tot[JDIR]; j++){
      for (i=0; i<grid->np_tot[IDIR]; i++){

        grid->dV[k][j][i] = grid->dx[IDIR][i]*
                            grid->dx[JDIR][j]*
                            grid->dx[KDIR][k];
      }
    }
  }

  #ifdef PARALLEL
  #if (GRAV_BOUNDARY == GRAV_PERIODIC)
    int left_rank, right_rank;
    int left_coord[3], right_coord[3];

    for (idim=0; idim<3; idim++){
      if (grid->lbound[idim] != 0){
        for (j=0; j<3; j++){
          left_coord[j] = grid->coord[j];
        }
        left_coord[idim] = grid->nproc[idim]-1;

        MPI_Cart_rank(grid->cartcomm,left_coord,&left_rank);
        grid->l_nbr[idim] = left_rank;
      }

      if (grid->rbound[idim] != 0){
        for (j=0; j<3; j++){
          right_coord[j] = grid->coord[j];
        }
        right_coord[idim] = 0;

        MPI_Cart_rank(grid->cartcomm,right_coord,&right_rank);
        grid->r_nbr[idim] = right_rank;
      }
    }
  #endif

  // Initialize structure for boundary exchange

  InitXchg(grid, &(grid->int_estruct2d),    MPI_INT, 2);
  InitXchg(grid, &(grid->int_estruct3d),    MPI_INT, 3);
  InitXchg(grid, &(grid->double_estruct2d), MPI_DOUBLE, 2);
  InitXchg(grid, &(grid->double_estruct3d), MPI_DOUBLE, 3);
  
  #endif
}

/* *************************************************************** */
void FreeMGGrid(MGGrid *grid)
/*!
 * Free the arrays allocated for a MGGrid (coordinates, geometrical
 * coefficients and, in parallel, the exchange structures).
 *
 * \param [in,out] grid  pointer to the MGGrid structure
 *
 * \return  This function has no return value.
 *********************************************************************** */
{
  int idim;
  for (idim=0; idim<3; idim++){
    FreeArray1D((void *) grid->x[idim]);
    FreeArray1D((void *) grid->xl[idim]);
    FreeArray1D((void *) grid->xr[idim]);
    FreeArray1D((void *) grid->dx[idim]);
    if (!grid->uniform){
      FreeArray1D((void *) grid->dxp[idim]);
      FreeArray1D((void *) grid->dxm[idim]);
    }
    if (grid->xl_glob[idim] != NULL) FreeArray1D((void *)grid->xl_glob[idim]);
    if (grid->xr_glob[idim] != NULL) FreeArray1D((void *)grid->xr_glob[idim]);
    if (grid->dx_glob[idim] != NULL) FreeArray1D((void *)grid->dx_glob[idim]);
    if (grid->x_glob[idim]  != NULL) FreeArray1D((void *)grid->x_glob[idim]);
  }
  #ifdef PARALLEL
    FreeArray1D((void *) grid->l_nbr);
    FreeArray1D((void *) grid->r_nbr);
  #endif

  FreeArray3D((void ***) grid->dV);

  free(grid);
}
