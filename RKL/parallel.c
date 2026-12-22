/* ///////////////////////////////////////////////////////////////////// */
/*!
  \file
  \brief Distribute the grid among the processors.

  \authors A. Mandal (amandal@aip.de)
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "poisson.h"

#ifdef PARALLEL
static MPI_Comm cartcomm;
static int nleft[3], nright[3];

/* Communicators and neighbours of this processor, along (x1, x2, x3) */
void GetComm     (MPI_Comm *comm) {*comm = cartcomm;}
void GetCartComm (MPI_Comm *comm) {*comm = cartcomm;}
void GetNleft    (int *l) {int n; for (n=0; n<3; n++) l[n] = nleft[n];}
void GetNright   (int *r) {int n; for (n=0; n<3; n++) r[n] = nright[n];}
#endif

/* ********************************************************************* */
void SetDecomposition (cmdLine *cmd, Grid *grid)
/*!
 * Create the Cartesian topology and find which part of the global grid
 * belongs to this processor.
 *
 * \param [in]      cmd   setup; cmd->procs may contain the number of
 *                        processors along each direction
 * \param [in,out]  grid  pointer to the Grid structure
 *
 * \return  This function has no return value.
 *********************************************************************** */
{
  int idim, nloc, extra, coord;

  for (idim=0; idim<3; idim++){
    grid->nproc[idim]      = 1;
    grid->rank_coord[idim] = 0;
  }

  #ifdef PARALLEL
    int dims[3]    = {0,0,0};
    int periods[3] = {0,0,0};

    if (cmd->procs[IDIR] > 0){
      for (idim=0; idim<3; idim++) grid->nproc[idim] = cmd->procs[idim];
      if (grid->nproc[IDIR]*grid->nproc[JDIR]*grid->nproc[KDIR] != g_nprocs){
        print ("! SetDecomposition(): -dec does not match the number of processors\n");
        QUIT_SOLVER(1);
      }
    }else{ /* more processors along x3 than along x1 */
      MPI_Dims_create(g_nprocs, 3, dims);
      for (idim=0; idim<3; idim++) grid->nproc[idim] = dims[2-idim];
    }

    #if (GRAV_BOUNDARY == GRAV_PERIODIC)
      for (idim=0; idim<3; idim++) periods[idim] = 1;
    #endif
    MPI_Cart_create(MPI_COMM_WORLD, 3, grid->nproc, periods, 0, &cartcomm);
    MPI_Cart_coords(cartcomm, prank, 3, grid->rank_coord);
    for (idim=0; idim<3; idim++){
      MPI_Cart_shift(cartcomm, idim, 1, &nleft[idim], &nright[idim]);
    }
  #endif

  for (idim=0; idim<3; idim++){
    nloc  = grid->np_int_glob[idim]/grid->nproc[idim];
    extra = grid->np_int_glob[idim]%grid->nproc[idim];
    coord = grid->rank_coord[idim];

    grid->np_int[idim] = nloc + (coord < extra ? 1:0);
    grid->beg[idim]    = grid->gbeg[idim] + coord*nloc + MIN(coord, extra);
    grid->end[idim]    = grid->beg[idim] + grid->np_int[idim] - 1;

    if (nloc < grid->nghost[idim]){
      print ("! SetDecomposition(): too many processors along x%d\n", idim+1);
      QUIT_SOLVER(1);
    }
  }
}
