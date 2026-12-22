/* ///////////////////////////////////////////////////////////////////// */
/*!
  \file
  \brief Multipole expansion functions for calculating isolated boundary 
         condtions for gravity.

  \authors A. Mandal (amandal@aip.de)
  \date    December, 2022
*/
/* ///////////////////////////////////////////////////////////////////// */

#include "poisson.h"


/* ********************************************************************* */
void CalculateCOM(double ***rho, MGGrid *grd, double *x1cm, double *x2cm, double *x3cm)
/*! 
 * Calculate the centre of mass for a given density distribution.
 *
 * \param [in]      rho    pointer to the density array.
 * \param [in]      grd    pointer to the MGGrid structure.
 * \param [in, out] x1cm   pointer to the x1-component of COM.
 * \param [in, out] x2cm   pointer to the x2-component of COM.
 * \param [in, out] x3cm   pointer to the x3-component of COM.
 *
 * \return  This function has no return value.
 *********************************************************************** */
{
  int i,j,k;
  
  int ibeg = grd->lbeg[IDIR], iend = grd->lend[IDIR];
  int jbeg = grd->lbeg[JDIR], jend = grd->lend[JDIR];
  int kbeg = grd->lbeg[KDIR], kend = grd->lend[KDIR];
  
  double *x1 = grd->x[IDIR];
  double *x2 = grd->x[JDIR];
  double *x3 = grd->x[KDIR];
  
  double ***dvol = grd->dV;
  
  double sum_denox=0.0, sum_denoy=0.0, sum_denoz=0.0, sum_nu=0.0;
  

  for (k=kbeg; k<=kend; k++){
    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){
        sum_denox += rho[k][j][i]*x1[i]*dvol[k][j][i];
        sum_denoy += rho[k][j][i]*x2[j]*dvol[k][j][i];
        sum_denoz += rho[k][j][i]*x3[k]*dvol[k][j][i];
        sum_nu    += rho[k][j][i]*dvol[k][j][i];
      }
    }
  }
  
  #ifdef PARALLEL
    MPI_Allreduce(MPI_IN_PLACE, &sum_denox, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &sum_denoy, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &sum_denoz, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &sum_nu, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  #endif
  
  *x1cm = sum_denox/sum_nu;
  *x2cm = sum_denoy/sum_nu;
  *x3cm = sum_denoz/sum_nu;
}


/* ********************************************************************* */
void CalculateMoments(double ***rho, MGGrid *grd, int lmax, 
                      double x1cm, double x2cm, double x3cm, double *Qlm_C, double *Qlm_S)
/*! 
 * Calculate the multipole moments of the given density distribution.
 * The cosine (even) and sin (odd) terms of the multipole moments are given as,
 * \f[
 *    Q_{lm,C} = frac{(l-m)!}{(l+m)!} \int d^3\vec{x}' \rho(\vec{x}') \times
 *                                r'^{l} P_{lm}(cos\theta') cos(m\phi'), \\
 *    Q_{lm,S} = frac{(l-m)!}{(l+m)!} \int d^3\vec{x}' \rho(\vec{x}') \times
 *                                r'^{l} P_{lm}(cos\theta') sin(m\phi').
 * \f]
 *
 * \param [in]       rho    pointer to the density array.
 * \param [in]       grd    pointer to the MGGrid structure.
 * \param [in]       lmax   maximum value of l for the multipole expansion.
 * \param [in]       x1cm   x1-component of COM.
 * \param [in]       x2cm   x2-component of COM.
 * \param [in]       x3cm   x3-component of COM.
 * \param [in, out]  Qlm_C  pointer to an array where the cosine terms of the
                            moments will be stored.
 * \param [in, out]  Qlm_S  pointer to an array where the sin terms of the
                            moments will be stored.
 *
 * \return  This function has no return value.
 *********************************************************************** */
{  
  int    i,j,k,l,m;
  
  int ibeg = grd->lbeg[IDIR], iend = grd->lend[IDIR];
  int jbeg = grd->lbeg[JDIR], jend = grd->lend[JDIR];
  int kbeg = grd->lbeg[KDIR], kend = grd->lend[KDIR];

  double *x1 = grd->x[IDIR];
  double *x2 = grd->x[JDIR];
  double *x3 = grd->x[KDIR];

  double ***dvol = grd->dV;

  int    lm_size = (lmax+1)*(lmax+2)/2;
  int    idx, idx1, idx2;

  double r, phi, costh;
  double qlm_c, qlm_s;

  double ***r_arr     = ARRAY_3D(grd->np_tot[KDIR], 
                                 grd->np_tot[JDIR], 
                                 grd->np_tot[IDIR], double);
                                 
  double ***costh_arr = ARRAY_3D(grd->np_tot[KDIR], 
                                 grd->np_tot[JDIR], 
                                 grd->np_tot[IDIR], double);
                                 
  double ***phi_arr   = ARRAY_3D(grd->np_tot[KDIR], 
                                 grd->np_tot[JDIR], 
                                 grd->np_tot[IDIR], double);

  for (k=kbeg; k<=kend; k++){
    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){
        r_arr[k][j][i]     = sqrt(POW2(x1[i]-x1cm) + POW2(x2[j]-x2cm) + POW2(x3[k]-x3cm));
        costh_arr[k][j][i] = (x3[k]-x3cm)/r_arr[k][j][i];
    
        phi              = atan2(x2[j]-x2cm,x1[i]-x1cm);
        phi              = phi<0.0 ? phi + 2.*CONST_PI : phi;
        phi_arr[k][j][i] = phi;
      }
    }
  }

  double assLegPoly1=0., assLegPoly2=0.;

  double ****assLegPoly = ARRAY_4D(lm_size, 
                                   grd->np_tot[KDIR], 
                                   grd->np_tot[JDIR], 
                                   grd->np_tot[IDIR], double);

  for (l=0; l<=lmax; l++){
    for (m=0; m<=l; m++){
      qlm_c = 0.0;
      qlm_s = 0.0;

      idx = (l*(l+1)/2)+m;
      idx1 = (l*(l-1)/2)+m;
      idx2 = ((l-1)*(l-2)/2)+m;

      for (k=kbeg; k<=kend; k++){
        for (j=jbeg; j<=jend; j++){
          for (i=ibeg; i<=iend; i++){
            r     = r_arr[k][j][i];
            costh = costh_arr[k][j][i];

            if (l-m>=2){
              assLegPoly1 = assLegPoly[idx1][k][j][i];
              assLegPoly2 = assLegPoly[idx2][k][j][i];
            }
            assLegPoly[idx][k][j][i] = calassocLegPolyLM(l,m,assLegPoly1,assLegPoly2,costh);
        
            phi = phi_arr[k][j][i];


            qlm_c += assLegPoly[idx][k][j][i]*cos(m*phi)*pow(r,l)*rho[k][j][i]*dvol[k][j][i];
            
            qlm_s += assLegPoly[idx][k][j][i]*sin(m*phi)*pow(r,l)*rho[k][j][i]*dvol[k][j][i];
          }
        }
      }
      
      qlm_c = ((double)factorial(l-m)/(double)factorial(l+m))*qlm_c;

      if (m!=0) qlm_c = 2.*qlm_c;

      qlm_s = 2.*((double)factorial(l-m)/(double)factorial(l+m))*qlm_s;

      Qlm_C[idx] = qlm_c;
      Qlm_S[idx] = qlm_s;

    }
  }
  
  #ifdef PARALLEL
    MPI_Barrier(MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, Qlm_C, lm_size, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, Qlm_S, lm_size, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  #endif

  FreeArray4D((void ****) assLegPoly);
  FreeArray3D((void ***) r_arr);
  FreeArray3D((void ***) costh_arr);
  FreeArray3D((void ***) phi_arr);

}
