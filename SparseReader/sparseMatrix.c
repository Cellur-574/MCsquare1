
#include <math.h>
#include <stdlib.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <ctype.h>

#include "sparseMatrix.h"

int freadSparseMCsquare(FILE *stream, const size_t NbrVoxels, const size_t NbrSpots, SparseMatrix *matrix) {
    uint32_t NonZeroVoxels, BeamID, LayerID, NbrContinuousValues, ReadVoxels, FirstIndex;
    float xcoord, ycoord;
    size_t NbrBytesRead;
    
    SparseMatrix *matrixTemp = createSparseMatrix(NbrVoxels, NbrSpots, 40000, GSL_SPMATRIX_COO);
    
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
            
            float data[NbrContinuousValues];

            NbrBytesRead = fread(&FirstIndex, sizeof(uint32_t), 1, stream);
            NbrBytesRead = fread(data, sizeof(float), NbrContinuousValues, stream);

            for(int j=0; j < NbrContinuousValues; j++)
              setValue(matrix, FirstIndex+j, spot, data[j]);
            
            if(ReadVoxels >= NonZeroVoxels)
              break;
      }
    }
    
    // TODO: block implementation
    //gsl_spmatrix_float_csr(matrix, matrixTemp);
    freeSparseMatrix(matrixTemp);
}

