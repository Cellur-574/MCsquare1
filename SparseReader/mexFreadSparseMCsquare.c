#include "mex.h"
#include "matrix.h"
#include <stdlib.h>
#include <stdio.h>
#include <stdint.h>
#include <math.h>

#include "sparseMatrix.h"

// Install https://www.gnu.org/software/gsl/
// mex mexFreadSparseMCsquare.c

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]){
  if ( mxIsChar(prhs[0]) != 1)
      mexErrMsgIdAndTxt( "MATLAB:freadSparseMCsquare:inputNotString",
              "Input must be a string.");
              
  const char *fileName = mxArrayToString(prhs[0]);
  const size_t NbrVoxels = (size_t) prhs[1];
  const size_t NbrSpots = (size_t) prhs[2];
  
  SparseMatrix *matrix = createSparseMatrix(NbrVoxels, NbrVoxels);
  
  FILE *fid = fopen(fileName, "rb");
  int res = freadSparseMCsquare(fid, NbrVoxels, NbrSpots, matrix);
  fclose(fid);
  
  //mxFree(fileName);
  freeSparseMatrix(matrix);
}

