/* ///////////////////////////////////////////////////////////////////// */
/*!
  \file
  \brief Printing, error messages and timing.

  \authors A. Mandal (amandal@aip.de)
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "poisson.h"

/* ********************************************************************* */
void print (const char *fmt, ...)
/*!
 * Print a message from the first processor only.
 *********************************************************************** */
{
  va_list args;

  if (prank != 0) return;
  va_start(args, fmt);
  vprintf(fmt, args);
  va_end(args);
  fflush(stdout);
}

/* ********************************************************************* */
void printLog (const char *fmt, ...)
/*!
 * Print a message from every processor.
 *********************************************************************** */
{
  va_list args;

  va_start(args, fmt);
  vprintf(fmt, args);
  va_end(args);
  fflush(stdout);
}

/* ********************************************************************* */
void SolverError (int condition, char *str)
/*!
 * If condition is true, print the message and stop.
 *********************************************************************** */
{
  if (condition){
    printLog ("! %s\n", str);
    QUIT_SOLVER(1);
  }
}

/* ********************************************************************* */
void ResetArray(void* arr, int n, size_t dsize)
/*!
 * Set the n elements (each of size dsize) of a contiguous array to zero.
 * Usually called through the macros ResetArray1D(), ResetArray2D() and
 * ResetArray3D() defined in poisson.h.
 *********************************************************************** */
{
  memset(arr, '\0', n*dsize);
}

/* ********************************************************************* */
double WallTime (void)
/*!
 * Return the elapsed time in seconds.
 *********************************************************************** */
{
  #ifdef PARALLEL
    return MPI_Wtime();
  #else
    return (double)clock()/CLOCKS_PER_SEC;
  #endif
}
