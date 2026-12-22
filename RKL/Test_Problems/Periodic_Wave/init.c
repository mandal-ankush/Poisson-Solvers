/* ///////////////////////////////////////////////////////////////////// */
/*!
  \file
  \brief Periodic density wave with an analytic potential.

  \authors A. Mandal (amandal@aip.de)
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "poisson.h"

#define KWAVE  (2.*CONST_PI)

/* ********************************************************************* */
void Init (double *rho, double x1, double x2, double x3)
/*!
 * Assign the density at the point (x1, x2, x3).
 *********************************************************************** */
{
  *rho = 1.0 + 0.5*sin(KWAVE*x1)*sin(KWAVE*x2)*cos(KWAVE*x3);
}

/* ********************************************************************* */
int AnalyticPotential (double *phi, double x1, double x2, double x3)
/*!
 * Assign the analytic potential at the point (x1, x2, x3), used to compute
 * the error of the solution.
 *
 * \return  YES, or NO if the analytic solution is not known.
 *********************************************************************** */
{
  *phi = -4.*CONST_PI*0.5*sin(KWAVE*x1)*sin(KWAVE*x2)*cos(KWAVE*x3)/(3.*KWAVE*KWAVE);
  return YES;
}
