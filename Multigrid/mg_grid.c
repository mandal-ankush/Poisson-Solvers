/* ///////////////////////////////////////////////////////////////////// */
/*!
  \file
  \brief Create the grid of each multigrid level used by the Poisson solver.

  \authors A. Mandal (amandal@aip.de)
  \date    July 2025
*/
/* ///////////////////////////////////////////////////////////////////// */

#include "poisson.h"

/* *************************************************************** */
void MakeMGGrids(MGGrid **grids, int mg_nlevel, Grid *grd)
/*!
 * Build the hierarchy of multigrid levels. Level 0 copies the interior
 * coordinates of the Grid; every coarser level merges two cells per
 * direction. For each level the ghost-cell coordinates (extension at the
 * physical boundaries or exchange between processors), cell centres, volumes
 * and the boundary-exchange structures are computed.
 *
 * \param [out] grids      array of pointers to the MGGrid structures (one
 *                         per level, already allocated)
 * \param [in]  mg_nlevel  number of multigrid levels
 * \param [in]  grd        pointer to the Grid structure
 *
 * \return  This function has no return value.
 *********************************************************************** */
{
  int i, j, k, l, idim;
  int gp, ngh;
  double dxmin_loc, dxmin_glob, dlmin_loc, dlmin_glob;
  double *xl, *xr, *dx, *x;
  int ibeg, iend;

  gp = MAX(grd->nghost[0],MAX(grd->nghost[1],grd->nghost[2]));

  int uniform = 1;
  for (l=0; l<mg_nlevel; l++){
    grids[l]->level = l;
    for (idim=0; idim<3; idim++){
      grids[l]->lbound[idim] = grd->lbound[idim];
      grids[l]->rbound[idim] = grd->rbound[idim];
      grids[l]->nproc[idim]  = grd->nproc[idim];
      grids[l]->coord[idim]  = grd->rank_coord[idim];
      grids[l]->ngh[idim]    = grd->nghost[idim];

      grids[l]->xl_glob[idim] = NULL;
      grids[l]->xr_glob[idim] = NULL;
      grids[l]->dx_glob[idim] = NULL;
      grids[l]->x_glob[idim] = NULL;

      #ifdef PARALLEL
        grids[l]->rank = prank;

        GetComm(&(grids[l]->comm));
        GetCartComm(&(grids[l]->cartcomm));

        grids[l]->l_nbr = ARRAY_1D(3, int);
        grids[l]->r_nbr = ARRAY_1D(3, int);

        GetNleft(grids[l]->l_nbr);
        GetNright(grids[l]->r_nbr);
      #endif

      uniform *= grd->uniform[idim] == 1 ? 1 : 0;
    }
    grids[l]->uniform = uniform;

    grids[l]->gp = gp;

    dlmin_loc = 1.e99;
    if (l==0){
      for (idim=0; idim<3; idim++){
        ngh = grids[l]->ngh[idim];

        grids[l]->np_int_glob[idim] = grd->np_int_glob[idim];
        grids[l]->np_tot_glob[idim] = grids[l]->np_int_glob[idim] + 2*ngh;

        grids[l]->np_int[idim]  = grd->np_int[idim];
        grids[l]->np_tot[idim]  = grids[l]->np_int[idim] + 2*ngh;

        ibeg = grids[l]->lbeg[idim]    = ngh;
        iend = grids[l]->lend[idim]    = ngh + grids[l]->np_int[idim] - 1;

        grids[l]->x[idim]  = ARRAY_1D(grids[l]->np_tot[idim], double);
        grids[l]->xl[idim] = ARRAY_1D(grids[l]->np_tot[idim], double);
        grids[l]->xr[idim] = ARRAY_1D(grids[l]->np_tot[idim], double);
        grids[l]->dx[idim] = ARRAY_1D(grids[l]->np_tot[idim], double);

        xl = grids[l]->xl[idim];
        xr = grids[l]->xr[idim];
        x  = grids[l]->x[idim];
        dx = grids[l]->dx[idim];

        // copy only the inter points, the boundary points will be calculated
        for (i=ibeg; i<=iend; i++){
          xl[i] = grd->xl[idim][i - ibeg + grd->lbeg[idim]];
          xr[i] = grd->xr[idim][i - ibeg + grd->lbeg[idim]];
          dx[i] = xr[i] - xl[i];
        }
      }
    }else{
      for (idim=0; idim<3; idim ++){
        ngh = grids[l]->ngh[idim];
        grids[l]->np_int_glob[idim] = (grids[l-1]->np_int_glob[idim])/2;
        grids[l]->np_int[idim] = (grids[l-1]->np_int[idim])/2;

        grids[l]->np_tot_glob[idim] = grids[l]->np_int_glob[idim] + 2*ngh;
        grids[l]->np_tot[idim] = grids[l]->np_int[idim] + 2*ngh;

        ibeg = grids[l]->lbeg[idim]    = ngh;
        iend = grids[l]->lend[idim]    = ngh + grids[l]->np_int[idim] - 1;

        grids[l]->x[idim]   = ARRAY_1D(grids[l]->np_tot[idim], double);
        grids[l]->xl[idim]  = ARRAY_1D(grids[l]->np_tot[idim], double);
        grids[l]->xr[idim]  = ARRAY_1D(grids[l]->np_tot[idim], double);
        grids[l]->dx[idim]  = ARRAY_1D(grids[l]->np_tot[idim], double);

        int fi = grids[l-1]->lbeg[idim];
        int fstep = 2;           /* two fine cells per coarse cell */
        for (i=grids[l]->lbeg[idim]; i<= grids[l]->lend[idim]; i++){
          grids[l]->xl[idim][i] = grids[l-1]->xl[idim][fi];
          grids[l]->xr[idim][i] = grids[l-1]->xr[idim][fi+fstep-1];
          grids[l]->dx[idim][i] = grids[l]->xr[idim][i] - grids[l]->xl[idim][i];
          fi += fstep;
        }
      }
    }

    // now boundary points
    for (idim=0; idim<3; idim++){
      ngh = grids[l]->ngh[idim];
      xl  = grids[l]->xl[idim];
      xr  = grids[l]->xr[idim];
      dx  = grids[l]->dx[idim];

      ibeg = grids[l]->lbeg[idim];
      iend = grids[l]->lend[idim];

      if (grids[l]->lbound[idim] != 0){
        for (i=0; i<ngh; i++){
          dx[i] = dx[ibeg];
          xl[i] = xl[ibeg] - (double)(ngh - i)*dx[ibeg];
          xr[i] = xl[i] + dx[ibeg];
        }
      }

      if (grids[l]->rbound[idim] != 0){
        for (i=0; i<ngh; i++){
          dx[iend+i+1] = dx[iend];
          xl[iend+i+1] = xl[iend] + (double)(i + 1)*dx[iend];
          xr[iend+i+1] = xl[iend] + (double)(i + 2)*dx[iend];
        }
      }
    }
    #ifdef PARALLEL
    CoordinateExchange(grids[l], grids[l]->xl);
    CoordinateExchange(grids[l], grids[l]->xr);
    CoordinateExchange(grids[l], grids[l]->dx);
    #endif

    dlmin_loc = 1e99;
    for (idim=0; idim<3; idim++){
      // Now calculate the cell centers
      ibeg = grids[l]->lbeg[idim];
      iend = grids[l]->lend[idim];
      ngh  = grids[l]->ngh[idim];

      x   = grids[l]->x[idim];
      xl  = grids[l]->xl[idim];
      xr  = grids[l]->xr[idim];

      for (i=0; i<grids[l]->np_tot[idim]; i++){
        x[i] = 0.5*(xl[i] + xr[i]);
      }

      dxmin_loc = 1e99;
      /* if not uniform then calculate the forward and backward difference */
      if (!grids[l]->uniform){
        grids[l]->dxp[idim] = ARRAY_1D(grids[l]->np_tot[idim], double);
        grids[l]->dxm[idim] = ARRAY_1D(grids[l]->np_tot[idim], double);

        for (i=ibeg; i<= iend; i++){
          grids[l]->dxp[idim][i] = x[i+1] - x[i];
          grids[l]->dxm[idim][i] = x[i] - x[i-1];

          dxmin_loc = MIN(dxmin_loc,MIN(grids[l]->dxp[idim][i],grids[l]->dxm[idim][i]));
        }

        dxmin_glob = dxmin_loc;
        #ifdef PARALLEL
        MPI_Allreduce(&dxmin_loc, &dxmin_glob, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
        #endif
        grids[l]->dxmin[idim] = dxmin_glob;
        dlmin_loc = MIN(dlmin_loc, dxmin_glob);
      }

      dlmin_glob = dlmin_loc;
      #ifdef PARALLEL
      MPI_Allreduce(&dlmin_loc, &dlmin_glob, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
      #endif
      grids[l]->dlmin = dlmin_glob;

    }

    // calculate volume
    grids[l]->dV = ARRAY_3D(grids[l]->np_tot[KDIR],
                           grids[l]->np_tot[JDIR],
                           grids[l]->np_tot[IDIR], double);

    for (k=0; k<grids[l]->np_tot[KDIR]; k++){
      for (j=0; j<grids[l]->np_tot[JDIR]; j++){
        for (i=0; i<grids[l]->np_tot[IDIR]; i++){
          grids[l]->dV[k][j][i] = grids[l]->dx[IDIR][i]*
                                  grids[l]->dx[JDIR][j]*
                                  grids[l]->dx[KDIR][k];
        }
      }
    }

    #ifdef PARALLEL
    #if (GRAV_BOUNDARY == GRAV_PERIODIC)
    int left_rank, right_rank;
    int left_coord[3], right_coord[3];

    for (idim=0; idim<3; idim++){
      if (grids[l]->lbound[idim] != 0){
        for (j=0; j<3; j++){
          left_coord[j] = grids[l]->coord[j];
        }
        left_coord[idim] = grids[l]->nproc[idim]-1;

        MPI_Cart_rank(grids[l]->cartcomm, left_coord, &left_rank);
        grids[l]->l_nbr[idim] = left_rank;
      }

      if (grids[l]->rbound[idim] != 0){
        for (j=0; j<3; j++){
          right_coord[j] = grids[l]->coord[j];
        }
        right_coord[idim] = 0;

        MPI_Cart_rank(grids[l]->cartcomm, right_coord, &right_rank);
        grids[l]->r_nbr[idim] = right_rank;
      }
    }
    #endif

    #if (GRAV_BOUNDARY == GRAV_ISOLATED)
    for (idim=0; idim<3; idim++){
      if (grids[l]->coord[idim] == 0){
        grids[l]->l_nbr[idim] = MPI_PROC_NULL;
      }
      if (grids[l]->coord[idim] == grids[l]->nproc[idim] -1){
        grids[l]->r_nbr[idim] = MPI_PROC_NULL;
      }
    }
    #endif

    // Initialize structure for boundary exchange
    InitXchg(grids[l], &(grids[l]->int_estruct2d),    MPI_INT, 2);
    InitXchg(grids[l], &(grids[l]->int_estruct3d),    MPI_INT, 3);
    InitXchg(grids[l], &(grids[l]->double_estruct2d), MPI_DOUBLE, 2);
    InitXchg(grids[l], &(grids[l]->double_estruct3d), MPI_DOUBLE, 3);
    
    #endif

    for (idim=0; idim<3; idim++){
      grids[l]->dxbeg_root[idim] = grids[0]->dx[idim][grids[0]->lbeg[idim]-1];
      grids[l]->dxend_root[idim] = grids[0]->dx[idim][grids[0]->lend[idim]+1];

      grids[l]->xcbeg_root[idim] = grids[0]->x[idim][grids[0]->lbeg[idim]-1];
      grids[l]->xcend_root[idim] = grids[0]->x[idim][grids[0]->lend[idim]+1];
    }

  }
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
