/* ///////////////////////////////////////////////////////////////////// */
/*!
  \file
  \brief Density of a Gaussian sphere with an analytic potential.

  \authors A. Mandal (amandal@aip.de)
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "poisson.h"

#define MASS   1.0
#define SIGMA  0.15

/* ********************************************************************* */
void Init (double *rho, double x1, double x2, double x3)
/*!
 * Assign the density at the point (x1, x2, x3).
 *********************************************************************** */
{
  double r2 = x1*x1 + x2*x2 + x3*x3;

  *rho = MASS/pow(2.*CONST_PI*SIGMA*SIGMA, 1.5)*exp(-0.5*r2/(SIGMA*SIGMA));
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
  double r = sqrt(x1*x1 + x2*x2 + x3*x3);

  if (r < 1.e-10*SIGMA) *phi = -MASS*sqrt(2./CONST_PI)/SIGMA;
  else                  *phi = -MASS*erf(r/(sqrt(2.)*SIGMA))/r;
  return YES;
}
