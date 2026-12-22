/* ///////////////////////////////////////////////////////////////////// */
/*!
  \file
  \brief Memory allocation functions.

  Provides essential functions for allocating and deallocating 
  multi-dimensional arrays.   
  The functions Array1D(), Array2D(), Array3D(), Array4D() can be 
  used to allocate storage for 1-D, 2-D, 3-D and 4-D arrays 
  of any data type with indices starting at 0.
  They are typically invoked from within a corresponding macros
  that handles type casting automatically, e.g., 
  \code
     char *s;
     double **q;
     s = ARRAY_1D(20, char);
     q = ARRAY_2D(30,40,double);
  \endcode
  will allocate memory for a 1D char array with \c 20 elements and a 
  2D double arrays of \c 30x40 elements
  
  (from the PLUTO code, http://plutocode.ph.unito.it)

  \author A. Mignone (andrea.mignone@unito.it)
  \date   June 24, 2019
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "poisson.h"
#define NONZERO_INITIALIZE YES /* Fill arrays to nonsense values to catch
                                  uninitialized values later in the code */

#define ARRAYS_DEBUG  NO

#define NMAX_ARRAYS    2048
#if ARRAYS_DEBUG
static char *p1_list[NMAX_ARRAYS];
static char **p2_list[NMAX_ARRAYS];
static char ***p3_list[NMAX_ARRAYS];
static char ****p4_list[NMAX_ARRAYS];

static int p1_count=0;
static int p2_count=0;
static int p3_count=0;
static int p4_count=0;
#endif

/* ********************************************************************* */
char *Array1D (int nx, size_t dsize)
/*! 
 * Allocate memory for a 1-D array of any basic data type starting 
 * at 0.
 *
 * \param [in] nx    number of elements to be allocated
 * \param [in] dsize data-type of the array to be allocated
 * 
 * \return A pointer of type (char *) to the allocated memory area. 
 *********************************************************************** */
{
  char *v;
  v = (char *) malloc (nx*dsize);
  SolverError (!v, "Allocation failure in Array1D");
  g_usedMemory += nx*dsize;

  #if ARRAYS_DEBUG
  p1_list[p1_count++] = v;
  printLog ("> Array1D(): called %d times, nx = %d\n", p1_count, nx);
  #endif
  
  #if NONZERO_INITIALIZE == YES
  if (dsize==sizeof(double)){
    int i;
    double *q;
    q = (double *) v;
    for (i = nx; i--; ) q[i] =sqrt(-1.0); 
  }
  #endif
  return v;
}
/* ********************************************************************* */
void FreeArray1D (void *v)
/*! 
 * Free memory allocated by the pointer *v.
 *
 *********************************************************************** */
{
  free ((char *)v);
  #if ARRAYS_DEBUG
  printLog ("> FreeArray1D() called (%d)\n", --p1_count);
  #endif
}

/* ********************************************************************* */
char **Array2D (int nx, int ny, size_t dsize)
/*! 
 * Allocate memory for a 2-D array of any basic data type.
 *
 * \param [in] nx    number of elements in the 2nd dimension
 * \param [in] ny    number of elements in the 1st dimension
 * \param [in] dsize data-type of the array to be allocated
 * 
 * \return A pointer of type (char **) to the allocated memory area 
 *         with index range [0...nx-1][0...ny-1]
 *          
 *********************************************************************** */
{
  int i;
  char **m;
 
  m    = (char **)malloc ((size_t) nx*sizeof(char *));
  SolverError (!m, "Allocation failure in Array2D (1)");
  m[0] = (char *) malloc ((size_t) nx*ny*dsize);
  SolverError (!m[0],"Allocation failure in Array2D (2)");
 
  for (i = 1; i < nx; i++) m[i] = m[(i - 1)] + ny*dsize;
 
  g_usedMemory += nx*ny*dsize + nx*sizeof(char *);
  
  #if ARRAYS_DEBUG
  p2_list[p2_count++] = m;
  printLog ("> Array2D(): called %d times, [nx, ny] = [%d, %d]\n", p2_count, nx, ny);
  #endif

  #if NONZERO_INITIALIZE == YES
   if (dsize==sizeof(double)){
     int j;
     double **q;
     q = (double **)m;
     for (i = nx; i--; ){
     for (j = ny; j--; ){
       q[i][j] = sqrt(-1.0);
     }} 
   }
  #endif

  return m;
}
/* ********************************************************************* */
void FreeArray2D (void **m)
/*! 
 * Free memory allocated by the double pointer **v.
 *
 *********************************************************************** */
{
  free ((char *) m[0]);
  free ((char *) m);
  #if ARRAYS_DEBUG
  printLog ("> FreeArray2D() called (%d)\n", --p2_count);
  #endif
}

/* ********************************************************************* */
char ***Array3D (int nx, int ny, int nz, size_t dsize)
/*! 
 * Allocate memory for a 3-D array of any basic data type.
 *
 * \param [in] nx    number of elements in the 3rd dimension
 * \param [in] ny    number of elements in the 2nd dimension
 * \param [in] nz    number of elements in the 1st dimension
 * \param [in] dsize data-type of the array to be allocated
 * 
 * \return A pointer of type (char ***) to the allocated memory area 
 *         with index range [0...nx-1][0...ny-1][0...nz-1]
 *          
 *********************************************************************** */
{
  int i, j;
  char ***m;

  m = (char ***) malloc ((size_t) nx*sizeof (char **));
  SolverError (!m, "Allocation failure in Array3D (1)");

  m[0] = (char **) malloc ((size_t) nx*ny*sizeof(char *));
  SolverError (!m[0],"Allocation failure in Array3D (2)");

  m[0][0] = (char *) malloc ((size_t) nx*ny*nz*dsize);
  SolverError (!m[0][0],"Allocation failure in Array3D (3)");

/* ---------------------------
       single subscript: i
   --------------------------- */

  for (i = 1; i < nx; i++) m[i] = m[i - 1] + ny;
  
/* ---------------------------
     double subscript:
     
      (i,0)  (0,j) 
      (i,j)  
   --------------------------- */
  
  for (j = 1; j < ny; j++) m[0][j] = m[0][j - 1] + nz*dsize;
  for (i = 1; i < nx; i++) m[i][0] = m[i - 1][0] + ny*nz*dsize;

  for (i = 1; i < nx; i++) {
  for (j = 1; j < ny; j++) {
    m[i][j] = m[i][j - 1] + nz*dsize;
  }}

  for (j = 0; j < ny; j++){
  for (i = 0; i < nx; i++){
    if (m[i][j] == NULL){
      printLog ("! Allocation failure in Array3D\n");
      QUIT_SOLVER(1);
    }
  }}
  
  g_usedMemory += nx*ny*nz*dsize;
  
  #if ARRAYS_DEBUG
  p3_list[p3_count++] = m;
  printLog ("> Array3D(): called %d times, [nx, ny, nz] = [%d, %d, %d]\n",
            p3_count, nx, ny, nz);
  #endif

  #if NONZERO_INITIALIZE == YES
  if (dsize==sizeof(double)){
    double ***q;
    int k;
    q = (double ***)m;
    for (i = nx; i--; ){
    for (j = ny; j--; ){
    for (k = nz; k--; ){
      q[i][j][k] = sqrt(-1.0); 
    }}}
  }
  #endif

  return m;
}
/* ********************************************************************* */
void FreeArray3D (void ***m) 
/*! 
 * Free memory allocated by the pointer ***v.
 *
 *********************************************************************** */
{
  free ((char *) m[0][0]);
  free ((char *) m[0]);
  free ((char *) m);
  #if ARRAYS_DEBUG
  printLog ("> FreeArray3D() called (%d)\n", --p3_count);
  #endif
}

/* ********************************************************************* */
char ****Array4D (int nx, int ny, int nz, int nv, size_t dsize)
/*! 
 * Allocate memory for a 4-D array of any basic data type.
 *
 * \param [in] nx    number of elements in the 4th dimension
 * \param [in] ny    number of elements in the 3rd dimension
 * \param [in] nz    number of elements in the 2nd dimension
 * \param [in] nv    number of elements in the 1st dimension
 * \param [in] dsize data-type of the array to be allocated
 * 
 * \return A pointer of type (char ****) to the allocated memory area 
 *         with index range [0...nx-1][0...ny-1][0...nz-1][0...nv-1]
 *          
 *********************************************************************** */
{
  int i, j, k;
  char ****m;

  m = (char ****) malloc ((size_t) nx*sizeof (char ***));
  SolverError (!m, "Allocation failure in Array4D (1)");

  m[0] = (char ***) malloc ((size_t) nx*ny*sizeof (char **));
  SolverError (!m[0], "Allocation failure in Array4D (2)");

  m[0][0] = (char **) malloc ((size_t) nx*ny*nz*sizeof (char *));
  SolverError (!m[0][0], "Allocation failure in Array4D (3)");

  m[0][0][0] = (char *) malloc ((size_t) nx*ny*nz*nv*dsize);
  SolverError (!m[0][0][0], "Allocation failure in Array4D (4)");

/* ---------------------------
       single subscript: i
   --------------------------- */
   
  for (i = 1; i < nx; i++) m[i] = m[i - 1] + ny;

/* ---------------------------
     double subscript:
     
      (i,0)  (0,j) 
      (i,j)  
   --------------------------- */

  for (i = 1; i < nx; i++) {
    m[i][0] = m[i - 1][0] + ny*nz;
  }
  for (j = 1; j < ny; j++) {
    m[0][j] = m[0][j - 1] + nz;
  }

  for (i = 1; i < nx; i++) {
  for (j = 1; j < ny; j++) {
    m[i][j] = m[i][j - 1] + nz;
  }}

/* ---------------------------
     triple subscript:
     
     (i,0,0) (0,j,0) (0,0,k)
     (i,j,0) (i,0,k) (0,j,k)
     (i,j,k)
   --------------------------- */

  for (i = 1; i < nx; i++) {
    m[i][0][0] = m[i - 1][0][0] + ny*nz*nv*dsize;
  }
  for (j = 1; j < ny; j++) {
    m[0][j][0] = m[0][j - 1][0] + nz*nv*dsize;
  }
  
  for (k = 1; k < nz; k++) {
    m[0][0][k] = m[0][0][k - 1] + nv*dsize;
  }
  
  
  for (i = 1; i < nx; i++) {
  for (j = 1; j < ny; j++) {
    m[i][j][0] = m[i][j - 1][0] + nz*nv*dsize;
  }}
   
  for (i = 1; i < nx; i++) {
  for (k = 1; k < nz; k++) {
    m[i][0][k] = m[i][0][k - 1] + nv*dsize;
  }}
  
  for (j = 1; j < ny; j++) {
  for (k = 1; k < nz; k++) {
    m[0][j][k] = m[0][j][k - 1] + nv*dsize;
  }}

  for (i = 1; i < nx; i++) {
    for (j = 1; j < ny; j++) {
      for (k = 1; k < nz; k++) {
        m[i][j][k] = m[i][j][k - 1] + nv*dsize;
      }
    }
  }
      
  g_usedMemory += nx*ny*nz*nv*dsize;
  #if ARRAYS_DEBUG
  p4_list[p4_count++] = m;
  printLog ("> Array4D(): called %d times, [nx, ny, nz, nv] = [%d, %d, %d, %d]\n",
            p4_count, nx, ny, nz, nv);
  #endif

  #if NONZERO_INITIALIZE == YES
  if (dsize==sizeof(double)){
    int l;
    double ****q;
    q = (double ****)m;
    for (i = nx; i--; ){
    for (j = ny; j--; ){
    for (k = nz; k--; ){
    for (l = nv; l--; ){
      q[i][j][k][l] = sqrt(-1.0); 
    }}}}
  }
  #endif

  return m;
}

/* ********************************************************************* */
void FreeArray4D (void ****m)
/*! 
 * Free memory allocated by the pointer ****v.
 *
 *********************************************************************** */
{
  free ((char *) m[0][0][0]);
  free ((char *) m[0][0]);
  free ((char *) m[0]);
  free ((char *) m);
  #if ARRAYS_DEBUG
  printLog ("> FreeArray4D() called (%d)\n", --p4_count);
  #endif
}
