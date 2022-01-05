#include "mex.h"
#include "matrix.h"
#include <stdlib.h>
#include <stdio.h>
#include <stdint.h>
#include <math.h>

#include "sparseMatrix.h"
#include <gsl/gsl_spmatrix.h>

// Install https://www.gnu.org/software/gsl/
// mex mexFreadSparseMCsquare.c -L/usr/local/lib -lgsl -lgslcblas -lm

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]){
  if ( mxIsChar(prhs[0]) != 1)
      mexErrMsgIdAndTxt( "MATLAB:freadSparseMCsquare:inputNotString",
              "Input must be a string.");
              
  const char *fileName = mxArrayToString(prhs[0]);
  const size_t NbrVoxels = (size_t) mxGetScalar(prhs[1]);
  const size_t NbrSpots = (size_t) mxGetScalar(prhs[2]);
  
  printf("%d %d\n", NbrVoxels, NbrSpots);
  
  SparseMatrix *matrix = createSparseMatrix(NbrVoxels, NbrSpots, 1000, GSL_SPMATRIX_COO);
  
  
  FILE *fid = fopen(fileName, "rb");
  int res = freadSparseMCsquare(fid, NbrVoxels, NbrSpots, matrix);
  fclose(fid);
  
  //mxFree(fileName);
  freeSparseMatrix(matrix);
}

