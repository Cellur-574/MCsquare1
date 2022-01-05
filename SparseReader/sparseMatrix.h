
#ifndef __SPARSE_MATRIX_H__
#define __SPARSE_MATRIX_H__

#include <stdlib.h>

typedef struct SparseVector{
  size_t n;
  size_t nnz;
  size_t *indices;
  float *values;
} SparseVector;

typedef struct SparseMatrix{
  size_t m;
  size_t n;
  SparseVector *vectors;
} SparseMatrix;


// Top-level API
void freadSparseMCsquare(FILE *stream, const size_t NbrVoxels, const size_t NbrSpots, SparseMatrix *matrix);

// Part of sparse matrix API
SparseMatrix* createSparseMatrix(const size_t m, const size_t n);
void freeSparseMatrix(SparseMatrix *m);
void freeSparseVector(SparseVector *v);
void appendValues(SparseMatrix *m, const size_t spot, const size_t firstIndex, const size_t nnz, const float *values);
float getValue(const SparseMatrix *m, const size_t i, const size_t j);
void transposeSparseMatrix(const SparseMatrix *m);
void addSparseMatrix(SparseMatrix *c, const SparseMatrix *a, const SparseMatrix *b);
size_t nnz(const SparseMatrix *m);
void multiplyWithVector(const SparseMatrix *A, const float *x, float *y);
void scaleColumns(SparseMatrix *A, const float *x);


#endif // ! __SPARSE_MATRIX_H__

