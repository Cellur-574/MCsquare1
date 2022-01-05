

#ifndef __SPBLAS_FLOAT_H__
#define __SPBLAS_FLOAT_H__

#include <stdlib.h>
#include <gsl/gsl_spmatrix.h>
#include <gsl/gsl_spblas.h>
#include <gsl/gsl_vector.h>


int
gsl_spblas_float_dgemv(const CBLAS_TRANSPOSE_t TransA, const double alpha,
                 const gsl_spmatrix_float *A, const gsl_vector *x,
                 const double beta, gsl_vector *y);

#endif // ! __SPBLAS_FLOAT_H__

