
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "include/sparseMat.h"
#include "include/pySparseMat.h"



csc_matrix *fromSparseMat(sparseMatrix* mat) {
  csc_matrix *csc_mat = instantiate_empty_csc(mat->columns);
  
  csc_mat->Ap[0] = 0;
  
  for (I colInd=0; colInd<mat->columns; colInd++) {
    I rowValInd = 0;
    
    for (I rowIndexInd=0; rowIndexInd<mat->rowIndexLen[colInd]; rowIndexInd++) {
      I rowIndex = mat->rowIndex[colInd][rowIndexInd];
      I rowIndexContNb = mat->rowIndexContNb[colInd][rowIndexInd];;
      
      I newLen = csc_mat->nnz + rowIndexContNb;
      
      if (csc_mat->Ai==NULL) {
        csc_mat->Ai = (I*) malloc(newLen*sizeof(I));
        csc_mat->Ax = (F*) malloc(newLen*sizeof(F));
      } else {
        csc_mat->Ai = (I*) realloc(csc_mat->Ai, newLen*sizeof(I));
        csc_mat->Ax = (F*) realloc(csc_mat->Ax, newLen*sizeof(F));
        if (csc_mat->Ai==NULL)
          printf("Out of memory. Requested: %d*%d bytes. Additional size = %d*%d bytes.\n", newLen, sizeof(I), rowIndexContNb, sizeof(I));
      }
      
      for (I rowValSubInd=0; rowValSubInd<rowIndexContNb; rowValSubInd++) {
        csc_mat->Ai[csc_mat->nnz] = rowIndex + rowValSubInd;
        csc_mat->Ax[csc_mat->nnz] = mat->rowVal[colInd][rowValInd];
        rowValInd++;
        csc_mat->nnz++;
      }
    }
    
    csc_mat->Ap[colInd+1] = csc_mat->nnz;
  }
  
  return csc_mat;
}


csc_matrix* instantiate_empty_csc(I n_col) { 
  csc_matrix *mat = (csc_matrix*) malloc(sizeof(csc_matrix));
  
  mat->nnz = 0;
  mat->columns = n_col;
  mat->Ai = NULL;
  mat->Ax = NULL;
  
  mat->Ap = (I*) malloc((n_col+1)*sizeof(I));
  
  for (I i=0; i<=n_col; i++)
    mat->Ap[i] = 0;
   
  return mat;
}

