
#include <math.h>
#include <stdlib.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <ctype.h>

#include "sparseMatrix.h"

void freadSparseMCsquare(FILE *stream, const size_t NbrVoxels, const size_t NbrSpots, SparseMatrix *matrix) {
  uint32_t NonZeroVoxels, BeamID, LayerID, NbrContinuousValues, ReadVoxels, FirstIndex;
  float xcoord, ycoord;
  size_t NbrBytesRead;
    
  for (int spot=0; spot<NbrSpots; spot++) {
    NbrBytesRead = fread(&NonZeroVoxels, sizeof(uint32_t), 1, stream);
        
    NbrBytesRead = fread(&BeamID, sizeof(uint32_t), 1, stream);
    NbrBytesRead = fread(&LayerID, sizeof(uint32_t), 1, stream);
    NbrBytesRead = fread(&xcoord, sizeof(float), 1, stream);
    NbrBytesRead = fread(&ycoord, sizeof(float), 1, stream);

    ReadVoxels = 0;
    
    while(1) {
      NbrBytesRead = fread(&NbrContinuousValues, sizeof(uint32_t), 1, stream);
      ReadVoxels += NbrContinuousValues;
      
      uint32_t firstIndex;
      float values[NbrContinuousValues]; // no malloc, no free

      NbrBytesRead = fread(&firstIndex, sizeof(uint32_t), 1, stream);
      NbrBytesRead = fread(&(values[0]), sizeof(float), NbrContinuousValues, stream);
      
      appendValues(matrix, spot, (size_t) firstIndex, NbrContinuousValues, &(values[0]));
      
      if(ReadVoxels >= NonZeroVoxels)
        break;
    }
  }
}

SparseMatrix* createSparseMatrix(const size_t m, const size_t n) {
  SparseMatrix *matrix = (SparseMatrix*) malloc(sizeof(SparseMatrix));
  
  matrix->m = m;
  matrix->n = n;
  matrix->vectors = (SparseVector*) malloc(n*sizeof(SparseVector));
  
  for (size_t i=0; i<n; i++) {
    matrix->vectors[i].n = m;
    matrix->vectors[i].nnz = 0;
  }
  
  return matrix;
}

void freeSparseMatrix(SparseMatrix *m) {
  for (int i=0; i<m->n ; i++)
    freeSparseVector(&(m->vectors[i]));
  
  free(m->vectors);
  free(m);
  m = NULL;
}

void setSparseVector(SparseMatrix *m, const size_t index, const SparseVector *v) {
  m->vectors[index] = *v;
}

void multiplyWithVector(const SparseMatrix *A, const float *x, float *y) {
  printf("(%lu, %lu) x %lu\n", A->m, A->n, A->n);
  
  for (size_t r=0; r<A->m; r++)
    y[r] = 0.0;
  
  size_t col, i;
  //#pragma omp parallel for private(col, i) shared(A, x, y)
  for (col=0; col<A->n; col++) {
    SparseVector* matrixCol = &(A->vectors[col]);
    
    for (i=0; i<matrixCol->nnz; i++) {
      if (matrixCol->indices[i] > A->m)
        fprintf(stderr, "Got index %lu for lenght %lu\n", matrixCol->indices[i], A->m);
      else
        y[matrixCol->indices[i]] += matrixCol->values[i]*x[col];
    }
  }
}

void freeSparseVector(SparseVector *v) {
  if (v->nnz) {
    free(v->values);
    free(v->indices);
  }
}

void appendValues(SparseMatrix *m, const size_t spot, const size_t firstIndex, const size_t nnz, const float *values) {
  SparseVector *v = &(m->vectors[spot]);
  
  if (!v->nnz) {
    v->indices = (size_t*) malloc(nnz*sizeof(size_t));
    v->values = (float*) malloc(nnz*sizeof(float));
  }
  else{
    v->indices = (size_t*) realloc(v->indices, (v->nnz+nnz)*sizeof(size_t));
    v->values = (float*) realloc(v->values, (v->nnz+nnz)*sizeof(float));
  }
  
  if (v->indices==NULL || v->values==NULL)
    fprintf(stderr, "Realloc failed!");
  
  for (size_t i=0; i<nnz; i++) {
    v->indices[v->nnz+i] = firstIndex+i;
    v->values[v->nnz+i] = values[i];
  }
  
  v->nnz += nnz;
}


