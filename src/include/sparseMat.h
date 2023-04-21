
#ifndef H_SPARSE_MAT
#define H_SPARSE_MAT


#define UNALLOCATED_COL_VAL 999999
#define BUFFER_LEN 1000000
#define ROW_INDEX_BUFFER_LEN 1000

typedef int32_t I;
typedef float F;


typedef struct{
  F **rowVal;
  I **rowIndex;
  I **rowIndexContNb;
  I *rowIndexLen;
  I *colIndex;
  I columns;
  I *_rowValLen;
} sparseMatrix;


void addEmptyColumn(sparseMatrix* mat, I col);
void addNewColumn(sparseMatrix* mat, F* val, I rowIndex, I len, I col);
void addCurrentColumn(sparseMatrix* mat, F* val, I rowIndex, I len, I col);
sparseMatrix* instantiate_empty(I n_col);


#endif
