/* ///////////////////////////////////////////////////////////////////// */
/*!
  \file
  \brief Density of two uniform spheres (no analytic potential is assigned).

  \authors A. Mandal (amandal@aip.de)
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "poisson.h"

/* ********************************************************************* */
void Init (double *rho, double x1, double x2, double x3)
/*!
 * Assign the density at the point (x1, x2, x3).
 *********************************************************************** */
{
  double r1 = sqrt(POW2(x1 - 0.4) + x2*x2 + x3*x3);
  double r2 = sqrt(POW2(x1 + 0.4) + POW2(x2 - 0.1) + x3*x3);

  *rho = 0.0;
  if (r1 < 0.25) *rho = 1.0;
  if (r2 < 0.15) *rho = 3.0;
}

/* ********************************************************************* */
int AnalyticPotential (double *phi, double x1, double x2, double x3)
/*!
 * \return  YES, or NO if the analytic solution is not known.
 *********************************************************************** */
{
  return NO;
}
