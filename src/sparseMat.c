
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "include/sparseMat.h"


void addEmptyColumn(sparseMatrix* mat, I col){
  mat->rowIndexLen[col] = 0;
  mat->_rowValLen[col] = 0;
}


void addNewColumn(sparseMatrix* mat, F* val, I rowIndex, I len, I col){
  if (!len)
    return;
  
  mat->rowVal[col] = (F*) malloc(len*sizeof(F));
  mat->rowIndex[col] = (I*) malloc(sizeof(I));
  mat->rowIndexContNb[col] = (I*) malloc(sizeof(I));
  
  memcpy(mat->rowVal[col], val, len*sizeof(F));
  
  mat->rowIndex[col][0] = rowIndex;
  mat->rowIndexContNb[col][0] = len;
  mat->rowIndexLen[col] = 1;
  mat->colIndex[col] = col;
  
  mat->_rowValLen[col] = len;
}
  
void addCurrentColumn(sparseMatrix* mat, F* val, I rowIndex, I len, I col){
  if (!len)
    return;
    
  int colExists = 0;
  
  for (I i=0; i<mat->columns; i++) {
    if (mat->colIndex[i] == col) {
      colExists = 1;
      break;
    }
  }
  
  if (!colExists)
    return addNewColumn(mat, val, rowIndex, len, col);
  
  I prevValLen = mat->_rowValLen[col];
  I newValLen = len + prevValLen;
  I prevRowLen = mat->rowIndexLen[col];
  I newRowLen = prevRowLen + 1;  
  
  mat->rowVal[col] = (F*) realloc(mat->rowVal[col], newValLen*sizeof(F));
  mat->rowIndex[col] = (I*) realloc(mat->rowIndex[col], newRowLen*sizeof(I));
  mat->rowIndexContNb[col] = (I*) realloc(mat->rowIndexContNb[col], newRowLen*sizeof(I));
  
  if (mat->rowVal[col]==NULL)
    printf("Out of memory");
  
  memcpy(&(mat->rowVal[col][prevValLen]), val, len*sizeof(F));
  
  mat->rowIndex[col][prevRowLen] = rowIndex;
  mat->rowIndexContNb[col][prevRowLen] = len;
  mat->rowIndexLen[col] = newRowLen;
  
  mat->_rowValLen[col] = newValLen;
}


sparseMatrix* instantiate_empty(I n_col) { 
  sparseMatrix *mat = (sparseMatrix*) malloc(sizeof(sparseMatrix));
  
  mat->rowVal = (F**) malloc(n_col*sizeof(F*));
  mat->rowIndex = (I**) malloc(n_col*sizeof(I*));
  mat->rowIndexContNb = (I**) malloc(n_col*sizeof(I*));
  mat->_rowValLen = (I*) malloc(n_col*sizeof(I));
  mat->rowIndexLen = (I*) malloc(n_col*sizeof(I));
  mat->colIndex = (I*) malloc(n_col*sizeof(I));
  
  for (I i=0; i<n_col; i++)
    mat->colIndex[i] = 999999;
  
  mat->columns = n_col;
   
  return mat;
}

