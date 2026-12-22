/* ///////////////////////////////////////////////////////////////////// */
/*!
  \file
  \brief Read poisson.ini and the command line and create the grid.

  \authors A. Mandal (amandal@aip.de)
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "poisson.h"

/* ********************************************************************* */
void ReadSetup (int argc, char *argv[], cmdLine *cmd)
/*!
 * Read the command line options and the [Grid] block of poisson.ini, e.g.
 * \verbatim
   X1-grid    1    -1.0    64    u    1.0
   \endverbatim
 * i.e., number of patches (always 1), left edge, number of cells, type of
 * the grid (always u = uniform) and right edge, as in pluto.ini.
 *
 * \param [in]   argc, argv  command line
 * \param [out]  cmd         pointer to the setup structure
 *
 * \return  This function has no return value.
 *********************************************************************** */
{
  int  i, idim, npatch, found[3] = {NO, NO, NO};
  char line[512], type[32];
  FILE *fp;

  strcpy (cmd->ini_file, "poisson.ini");
  for (idim=0; idim<3; idim++) cmd->procs[idim] = 0;

  for (i=1; i<argc; i++){
    if (!strcmp(argv[i],"-i") && i+1 < argc){
      snprintf (cmd->ini_file, sizeof(cmd->ini_file), "%s", argv[++i]);
    }else if (!strcmp(argv[i],"-dec") && i+3 < argc){
      for (idim=0; idim<3; idim++) cmd->procs[idim] = atoi(argv[++i]);
    }else{
      print ("Usage: %s [-i file.ini] [-dec n1 n2 n3]\n\n", argv[0]);
      print ("  -i    setup file (default poisson.ini)\n");
      print ("  -dec  number of processors along x1, x2 and x3\n");
      QUIT_SOLVER(1);
    }
  }

  fp = fopen(cmd->ini_file, "r");
  if (fp == NULL){
    print ("! ReadSetup(): can not open %s\n", cmd->ini_file);
    QUIT_SOLVER(1);
  }
  while (fgets(line, sizeof(line), fp) != NULL){
    for (idim=0; idim<3; idim++){
      char label[16];
      sprintf (label, "X%d-grid", idim+1);
      if (strncmp(line, label, strlen(label))) continue;

      if (sscanf(line+strlen(label), "%d %lf %d %31s %lf", &npatch, &cmd->xbeg[idim],
                 &cmd->npoint[idim], type, &cmd->xend[idim]) != 5 ||
          npatch != 1 || strcmp(type,"u") ||
          cmd->npoint[idim] < 1 || cmd->xend[idim] <= cmd->xbeg[idim]){
        print ("! ReadSetup(): invalid line in %s: %s", cmd->ini_file, line);
        print ("  Only one uniform patch is allowed, e.g. X1-grid 1 -1.0 64 u 1.0\n");
        QUIT_SOLVER(1);
      }
      found[idim] = YES;
    }
  }
  fclose(fp);

  for (idim=0; idim<3; idim++){
    if (!found[idim]){
      print ("! ReadSetup(): X%d-grid not found in %s\n", idim+1, cmd->ini_file);
      QUIT_SOLVER(1);
    }
  }
}

/* ********************************************************************* */
void SetGrid (cmdLine *cmd, Grid *grid)
/*!
 * Create the global and the local (uniform) grid.
 *
 * \param [in]   cmd   pointer to the setup structure
 * \param [out]  grid  pointer to the Grid structure
 *
 * \return  This function has no return value.
 *********************************************************************** */
{
  int i, idim, ngh, ibeg, iend, offset;
  double *x, *xl, *xr, *dx;

  for (idim=0; idim<3; idim++){
    ngh = grid->nghost[idim] = NGHOST;

    grid->np_int_glob[idim] = cmd->npoint[idim];
    grid->np_tot_glob[idim] = cmd->npoint[idim] + 2*ngh;
    grid->gbeg[idim]        = ngh;
    grid->gend[idim]        = ngh + cmd->npoint[idim] - 1;
    grid->uniform[idim]     = 1;

    grid->x_glob[idim]  = ARRAY_1D(grid->np_tot_glob[idim], double);
    grid->xr_glob[idim] = ARRAY_1D(grid->np_tot_glob[idim], double);
    grid->xl_glob[idim] = ARRAY_1D(grid->np_tot_glob[idim], double);
    grid->dx_glob[idim] = ARRAY_1D(grid->np_tot_glob[idim], double);

    x  = grid->x_glob[idim];
    xl = grid->xl_glob[idim];
    xr = grid->xr_glob[idim];
    dx = grid->dx_glob[idim];

    ibeg = grid->gbeg[idim];
    iend = grid->gend[idim];

    for (i=ibeg; i<=iend; i++){
      dx[i] = (cmd->xend[idim] - cmd->xbeg[idim])/(double)(cmd->npoint[idim]);
      xl[i] = cmd->xbeg[idim] + (double)(i - ibeg)*dx[i];
      xr[i] = xl[i] + dx[i];
    }
    for (i=0; i<ngh; i++){
      dx[i] = dx[ibeg];
      xl[i] = xl[ibeg] - (ngh - i)*dx[ibeg];
      xr[i] = xl[i] + dx[ibeg];

      dx[iend+i+1] = dx[iend];
      xl[iend+i+1] = xl[iend] + (i + 1)*dx[iend];
      xr[iend+i+1] = xl[iend] + (i + 2)*dx[iend];
    }
    for (i=0; i<grid->np_tot_glob[idim]; i++) x[i] = 0.5*(xl[i] + xr[i]);

    g_domBeg[idim] = xl[ibeg];
    g_domEnd[idim] = xr[iend];
  }

  /* -- local grid -- */

  SetDecomposition (cmd, grid);

  for (idim=0; idim<3; idim++){
    ngh = grid->nghost[idim];

    grid->np_tot[idim] = grid->np_int[idim] + 2*ngh;
    grid->lbeg[idim]   = ngh;
    grid->lend[idim]   = ngh + grid->np_int[idim] - 1;

    offset = grid->beg[idim] - ngh;
    grid->x[idim]  = grid->x_glob[idim]  + offset;
    grid->xr[idim] = grid->xr_glob[idim] + offset;
    grid->xl[idim] = grid->xl_glob[idim] + offset;
    grid->dx[idim] = grid->dx_glob[idim] + offset;

    grid->lbound[idim] = (grid->beg[idim] == grid->gbeg[idim]);
    grid->rbound[idim] = (grid->end[idim] == grid->gend[idim]);
  }

  IBEG = grid->lbeg[IDIR]; IEND = grid->lend[IDIR];
  JBEG = grid->lbeg[JDIR]; JEND = grid->lend[JDIR];
  KBEG = grid->lbeg[KDIR]; KEND = grid->lend[KDIR];

  NX1 = grid->np_int[IDIR]; NX1_TOT = grid->np_tot[IDIR];
  NX2 = grid->np_int[JDIR]; NX2_TOT = grid->np_tot[JDIR];
  NX3 = grid->np_int[KDIR]; NX3_TOT = grid->np_tot[KDIR];

  print ("> Grid:\n");
  for (idim=0; idim<3; idim++){
    print ("  X%d: [%10.4e, %10.4e], %5d point(s), %3d processor(s)\n", idim+1,
           g_domBeg[idim], g_domEnd[idim], grid->np_int_glob[idim], grid->nproc[idim]);
  }
}

/* ********************************************************************* */
void FreeGrid (Grid *grid)
/*!
 * Free the memory allocated by SetGrid().
 *********************************************************************** */
{
  int idim;
  for (idim=0; idim<3; idim++){
    FreeArray1D((void *) grid->x_glob[idim]);
    FreeArray1D((void *) grid->xr_glob[idim]);
    FreeArray1D((void *) grid->xl_glob[idim]);
    FreeArray1D((void *) grid->dx_glob[idim]);
  }
}
