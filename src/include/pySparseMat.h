
#ifndef H_PY_SPARSE_MAT
#define H_PY_SPARSE_MAT


#define UNALLOCATED_COL_VAL 999999
#define BUFFER_LEN 1000000
#define ROW_INDEX_BUFFER_LEN 1000

typedef int32_t I;
typedef float F;


typedef struct{
  F *Ax;
  I *Ap;
  I *Ai;
  I nnz;
  I columns;
} csc_matrix;


csc_matrix *fromSparseMat(sparseMatrix* mat);
csc_matrix* instantiate_empty_csc(I n_col);

#endif

