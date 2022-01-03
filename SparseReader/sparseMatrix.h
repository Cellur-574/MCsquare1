
#ifndef H_SPARSE
#define H_SPARSE

#include <stdlib.h>
#include <gsl/gsl_spmatrix.h>


#ifndef USE_OMP
  #define SparseMatrix gsl_spmatrix_float
  #define createSparseMatrix gsl_spmatrix_float_alloc
  #define freeSparseMatrix gsl_spmatrix_float_free
  #define freadSparseMatrix gsl_spmatrix_float_fread
  #define fwriteSparseMatrix gsl_spmatrix_float_fwrite
  #define getValue gsl_spmatrix_float_get
  #define setValue gsl_spmatrix_float_set
  #define transposeSparseMatrix gsl_spmatrix_float_transpose
  #define addSparseMatrix gsl_spmatrix_float_add
  #define scaleColumns gsl_spmatrix_float_scale_columns
  #define nnz gsl_spmatrix_nnz
  #define multiplyWithVector gsl_spblas_dgemv
#else // USE_OMP
  typedef struct SparseMatrix{
    size_t NBlocks;
    gsl_spmatrix *blocks;
  } SparseMatrix;

  SparseMatrix* createSparseMatrix(const size_t rows, const size_t columns);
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

#endif // ! H_SPARSE

