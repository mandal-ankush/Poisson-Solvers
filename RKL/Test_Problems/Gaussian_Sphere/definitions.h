#define  GRAV_BOUNDARY                  GRAV_ISOLATED   /* GRAV_ISOLATED, GRAV_PERIODIC */

/* -- RKL Options -- */

#define  S_TYPE                         ACC      /* ACC: increasing s, STAT: constant s */

/* -- Other Options -- */

#define  POISSON_EPS                    1e-8     /* tolerance: relative change per iteration */
#define  MP_LMAX                        4        /* multipole expansion at isolated boundaries */
#define  SHOW_POISSON_NORM              YES
