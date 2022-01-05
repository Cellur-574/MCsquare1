
#ifndef __SPARSE_MATRIX_H__
#define __SPARSE_MATRIX_H__

#include <stdlib.h>
#include <gsl/gsl_spmatrix.h>
#include <gsl/gsl_spblas.h>

#include "gsl_spblas_float_dgemv.h"


#ifndef USE_OMP
  #define SparseMatrix gsl_spmatrix_float
  #define Vector gsl_vector
  #define createVector gsl_vector_alloc
  #define createSparseMatrix gsl_spmatrix_float_alloc_nzmax
  #define freeSparseMatrix gsl_spmatrix_float_free
  #define freadSparseMatrix gsl_spmatrix_float_fread
  #define fwriteSparseMatrix gsl_spmatrix_float_fwrite
  #define getValue gsl_spmatrix_float_get
  #define setValue gsl_spmatrix_float_set
  #define transposeSparseMatrix gsl_spmatrix_float_transpose
  #define addSparseMatrix gsl_spmatrix_float_add
  #define scaleColumns gsl_spmatrix_float_scale_columns
  #define nnz gsl_spmatrix_nnz
  #define multiplyWithVector gsl_spblas_float_dgemv
#else // USE_OMP
  typedef struct SparseMatrix{
    size_t NBlocks;
    gsl_spmatrix *blocks;
  } SparseMatrix;
  
  #define Vector gsl_vector
  
  #define createVector gsl_vector_alloc
  SparseMatrix* createSparseMatrix(const size_t rows, const size_t columns, const size_t nzmax, const int sptype);
  void freeSparseMatrix(SparseMatrix *m);
  int freadSparseMatrix(FILE *stream, const SparseMatrix *m);
  int fwriteSparseMatrix(FILE *stream, const SparseMatrix *m);
  float getValue(const SparseMatrix *m, const size_t i, const size_t j);
  int setValue(const SparseMatrix *m, const size_t i, const size_t j, const float x);
  int transposeSparseMatrix(const SparseMatrix *m);
  int addSparseMatrix(SparseMatrix *c, const SparseMatrix *a, const SparseMatrix *b);
  size_t nnz(const SparseMatrix *m);
  int multiplyWithVector(const CBLAS_TRANSPOSE_t TransA, const double alpha, const SparseMatrix *A, const gsl_vector *x, const double beta, gsl_vector *y);
  int scaleColumns(SparseMatrix *A, const gsl_vector *x);
#endif

int freadSparseMCsquare(FILE *stream, const size_t NbrVoxels, const size_t NbrSpots, SparseMatrix *matrix);

#endif // ! __SPARSE_MATRIX_H__

