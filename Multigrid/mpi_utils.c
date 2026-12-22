/* ////////////////////////////////////////////// */
/*!
  \file
  \brief MPI functions for parallel communications at different levels of multigrid solver.

  \authors A. Mandal
  \date    December, 2022

*/
/* //////////////////////////////////////////// */

#include "poisson.h"

#ifdef PARALLEL


/* *************************************************************** */
void InitXchg(MGGrid *grid, Xchg *itype, MPI_Datatype datatype, int ndim)
/*!
 * Build the MPI derived datatypes, send/receive offsets and tags needed to
 * exchange the ghost zones of a (2D or 3D) array defined on a MGGrid, for
 * both the right-to-left and the left-to-right direction of every
 * dimension.
 *
 * \param [in]  grid      pointer to the MGGrid structure
 * \param [out] itype     pointer to the exchange structure to be filled
 * \param [in]  datatype  MPI datatype of one array element
 * \param [in]  ndim      number of dimensions of the array (2 or 3)
 *
 * \return  This function has no return value.
 *********************************************************************** */
{
  int nd, nb;

  int *gp = grid->ngh;
  int lsize[3], lsize_gp[3];

  for (nd = 0; nd<ndim; nd++){
    lsize[nd] = grid->np_int[nd];
    lsize_gp[nd] = lsize[nd] + 2*gp[nd];
  }

  int count[3];
  int blocklen[3];
  int stride[3];

  int type_size;
  MPI_Datatype ivector;

  int rank = grid->rank;

  //Right-to-Left
  for (nd=0; nd<ndim; nd++){
    count[nd] = 1;
    blocklen[nd] = gp[nd];
    stride[nd] = lsize_gp[nd];

    for (nb=0; nb<nd; nb++){
      blocklen[nd] *= lsize_gp[nb];
      stride[nd]   *= lsize_gp[nb];
    }
    for (nb=nd+1; nb<ndim; nb++){
      count[nd] *= lsize_gp[nb];
    }
  }

  for (nd=0; nd<ndim; nd++){
    if (count[nd] != 1){
      MPI_Type_vector(count[nd], blocklen[nd], stride[nd], datatype, &ivector);
    }else{
      MPI_Type_contiguous( blocklen[nd], datatype, &ivector);
    }

    MPI_Type_commit(&ivector);
    itype->type_rl[nd] = ivector;
  }

  // Left-to-Right
  for (nd=0; nd<ndim; nd++){
    count[nd] = 1;
    blocklen[nd] = gp[nd];
    stride[nd] = lsize_gp[nd];

    for (nb=0; nb<nd; nb++){
      blocklen[nd] *= lsize_gp[nb];
      stride[nd] *= lsize_gp[nb];
    }
    for (nb=nd+1; nb<ndim; nb++){
      count[nd] *= lsize_gp[nb];
    }
  }
  for (nd=0; nd<ndim; nd++){
    if (count[nd] != 1){
      MPI_Type_vector(count[nd], blocklen[nd], stride[nd], datatype, &ivector);
    }else{
      MPI_Type_contiguous( blocklen[nd], datatype, &ivector);
    }
    MPI_Type_commit(&ivector);
    itype->type_lr[nd] = ivector;
  }

  MPI_Type_size(datatype,&type_size);

  for (nd=0; nd<ndim; nd++){
    itype->tag1[nd] = nd*10 + 0;
    itype->tag2[nd] = nd*10 + 1;

    itype->sendb1[nd] = grid->lbeg[nd];
    itype->recvb1[nd] = grid->lend[nd] + 1;

    itype->sendb2[nd] = grid->lend[nd] - gp[nd] +1;
    itype->recvb2[nd] = 0;

    for (nb=0; nb<nd; nb++){
      itype->sendb1[nd] *= lsize_gp[nb];
      itype->recvb1[nd] *= lsize_gp[nb];
      itype->sendb2[nd] *= lsize_gp[nb];
      itype->recvb2[nd] *= lsize_gp[nb];
    }
    itype->sendb1[nd] *= type_size;
    itype->recvb1[nd] *= type_size;
    itype->sendb2[nd] *= type_size;
    itype->recvb2[nd] *= type_size;
  }
}

/* *************************************************************** */
void BExchange3D(char *buf, MPI_Datatype datatype, MGGrid *grid)
/*!
 * Exchange the ghost zones of a 3D array defined on a MGGrid with the
 * neighbouring processors (blocking MPI_Sendrecv), along all the
 * decomposed directions. The exchange datatypes are created with
 * InitXchg() and freed on exit.
 *
 * \param [in,out] buf       pointer to the first element of the array
 * \param [in]     datatype  MPI datatype of one array element
 * \param [in]     grid      pointer to the MGGrid structure
 *
 * \return  This function has no return value.
 *********************************************************************** */
{

  int nx, ny, nz;
  int error=1;
  int nd, nleft, nright, tag1, tag2, sendb, recvb;
  int *gp;
  int *l_nbr = grid->l_nbr;
  int *r_nbr = grid->r_nbr;
  MPI_Comm comm = grid->comm;

  int par_dim[3] = {0,0,0};

  DIM_EXPAND(par_dim[0] = grid->nproc[IDIR] > 1;  ,
             par_dim[1] = grid->nproc[JDIR] > 1;  ,
             par_dim[2] = grid->nproc[KDIR] > 1;)

  Xchg estruct;
  InitXchg(grid, &estruct, datatype, 3);

  MPI_Datatype itype;
  MPI_Status status;
  
  gp = grid->ngh;
  for (nd=0; nd<3; nd++){
    if (gp[nd]>0 && par_dim[nd] !=0){
      nleft = l_nbr[nd];
      nright = r_nbr[nd];
      itype = estruct.type_rl[nd];
      tag1 = estruct.tag1[nd];

      sendb = estruct.sendb1[nd];
      recvb = estruct.recvb1[nd];

      error = MPI_Sendrecv(&buf[sendb], 1, itype, nleft, tag1,
                           &buf[recvb], 1, itype, nright,tag1, comm, &status);

      nleft = l_nbr[nd];
      nright = r_nbr[nd];
      itype = estruct.type_lr[nd];
      tag2 = estruct.tag2[nd];

      sendb = estruct.sendb2[nd];
      recvb = estruct.recvb2[nd];

      error = MPI_Sendrecv(&buf[sendb], 1, itype, nright, tag2,
                           &buf[recvb], 1, itype, nleft,tag2, comm, &status);
    }
  }

  MPI_Barrier(MPI_COMM_WORLD);

  for (nd=0; nd<3; nd++){
    MPI_Type_free(&(estruct.type_rl[nd]));
    MPI_Type_free(&(estruct.type_lr[nd]));
  }
}


/* *************************************************************** */
void CoordinateExchange(MGGrid *grid, double **buf)
/*!
 * Fill the ghost values of the 1D coordinate arrays \c buf[idim] by
 * exchanging the boundary values with the left and right neighbouring
 * processors along every direction.
 *
 * \param [in]     grid  pointer to the MGGrid structure
 * \param [in,out] buf   array of 1D coordinate arrays, one per direction
 *
 * \return  This function has no return value.
 *********************************************************************** */
{
  int idim;

  int *beg   = grid->lbeg;
  int *end   = grid->lend;
  int *ngh   = grid->ngh;
  int *lneib = grid->l_nbr;
  int *rneib = grid->r_nbr;

  MPI_Comm comm = grid->comm;

  int left, right;
  int tag1,  tag2;
  MPI_Status status;

  for (idim=0; idim<DIMENSIONS; idim++){
    left  = lneib[idim];
    right = rneib[idim];

    // [FIX] Do not exchange across the physical domain boundary, also when
    // it is periodic: there the ghost coordinates are the extension of the
    // grid set by the caller, not the coordinates of the periodic partner
    // (e.g. phi ~ 2pi instead of phi < 0), which gave wrong cell spacings at
    // the first/last zones (wrong phi-acceleration in parallel runs).
    if (grid->lbound[idim] != 0) left  = MPI_PROC_NULL;
    if (grid->rbound[idim] != 0) right = MPI_PROC_NULL;


    tag1 = (idim+1)*100;
    tag2 = (idim+1)*100 + 1;

    MPI_Sendrecv(&(buf[idim][beg[idim]]), ngh[idim], MPI_DOUBLE, left, tag1,
                 &(buf[idim][end[idim]+1]), ngh[idim], MPI_DOUBLE, right, tag1, comm, &status);

    MPI_Sendrecv(&(buf[idim][end[idim]-ngh[idim]+1]), ngh[idim], MPI_DOUBLE, right, tag2,
                 &(buf[idim][0]), ngh[idim], MPI_DOUBLE, left, tag2, comm, &status);
  }
}


#endif
