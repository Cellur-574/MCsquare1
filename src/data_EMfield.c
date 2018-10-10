/*
This file is part of the MCsquare software
Copyright © 2016-2017 Université catholique de Louvain (UCL)
All rights reserved.

The MCsquare software has been developed by Kevin Souris from UCL in the context of a collaboration with IBA s.a.
Each use of this software must be attributed to Université catholique de Louvain (UCL, Louvain-la-Neuve). Any other additional authorizations may be asked to LTTO@uclouvain.be.
The MCsquare software is released under the terms of the open-source Apache 2.0 license. Anyone can use or modify the code provided that the Apache 2.0 license conditions are met. See the Apache 2.0 license for more details https://www.apache.org/licenses/LICENSE-2.0
The MCsquare software is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
*/


#include "include/data_EMfield.h"

void import_EMfield(char *file_name, DATA_CT *CT){

  char file_path[] = "./DataGrid.dat";
  FILE *file = fopen(file_path,"r");
  if(file == NULL){
    printf("Error: Unable to open \"%s\".\n", file_path);
    return NULL;
  }

  CT->Bx = (VAR_DATA*)malloc(CT->Nbr_voxels * sizeof(VAR_DATA));
  CT->By = (VAR_DATA*)malloc(CT->Nbr_voxels * sizeof(VAR_DATA));
  CT->Bz = (VAR_DATA*)malloc(CT->Nbr_voxels * sizeof(VAR_DATA));

  // grid size
  int EM_GridSize[3] = {201, 41, 201};
  VAR_DATA EM_VoxelLength[3] = {2, 2, 2};
  VAR_DATA EM_Origin[3] = {-200, -40, -200};
  int EM_Nbr_voxels = EM_GridSize[0]*EM_GridSize[1]*EM_GridSize[2];

  // centralize around CT
  EM_Origin[0] +=  CT->VoxelLength[0]*CT->GridSize[0]/2;
  EM_Origin[1] +=  CT->VoxelLength[1]*CT->GridSize[1]/2;
  EM_Origin[2] +=  CT->VoxelLength[2]*CT->GridSize[2]/2;

  // open EMfield variables
  VAR_DATA *Bx, *By, *Bz;
  Bx = (VAR_DATA*)malloc(EM_Nbr_voxels * sizeof(VAR_DATA));
  By = (VAR_DATA*)malloc(EM_Nbr_voxels * sizeof(VAR_DATA));
  Bz = (VAR_DATA*)malloc(EM_Nbr_voxels * sizeof(VAR_DATA));

  // buffer variables
  char garb[100];
  float garbf;
  fscanf(file, "# %s\n", garb);

  // start reading field file
  int i;
  for(i=0; i<EM_Nbr_voxels; i++){
    fscanf(file, "%f,%f,%f,%f,%f,%f\n", &garbf, &garbf, &garbf, &Bz[i], &By[i], &Bx[i]);
  }

  // resample EM values to fill the CT grid
  VAR_DATA CT_ind[3], EM_ind[3], pos[3];
  for(i=0; i<CT->Nbr_voxels; i++){
    // position index in CT coordinates - integers
    CT_ind[2] = floor( 1.0*i / (CT->GridSize[0]*CT->GridSize[1]) );
    CT_ind[1] = floor( 1.0*(i - CT_ind[2]*(CT->GridSize[0]*CT->GridSize[1]))/CT->GridSize[0]);
    CT_ind[0] = i - CT_ind[2]*(CT->GridSize[0]*CT->GridSize[1]) - CT_ind[1]*CT->GridSize[0];

    pos[0] = CT_ind[0] * CT->VoxelLength[0];// + CT->Origin[0];
    pos[1] = CT_ind[1] * CT->VoxelLength[1];// + CT->Origin[1];
    pos[2] = CT_ind[2] * CT->VoxelLength[2];// + CT->Origin[2];

    //position index in EM coordinates - floats
    EM_ind[0] = ( pos[0] - EM_Origin[0] ) / EM_VoxelLength[0];
    EM_ind[1] = ( pos[1] - EM_Origin[1] ) / EM_VoxelLength[1];
    EM_ind[2] = ( pos[2] - EM_Origin[2] ) / EM_VoxelLength[2];

    //printf("%d, %g,%g,%g, %g,%g,%g\n", i, CT_ind[0], CT_ind[1], CT_ind[2], EM_ind[0], EM_ind[1], EM_ind[2]);

    if(0 <= EM_ind[2] && EM_ind[0] < EM_GridSize[2]){
      CT->Bx[i] = Trilinear_Interpolation(EM_ind, Bx, EM_GridSize);
      CT->By[i] = Trilinear_Interpolation(EM_ind, By, EM_GridSize);
      CT->Bz[i] = Trilinear_Interpolation(EM_ind, Bz, EM_GridSize);

      //CT->Bx[i] = 0;
      //CT->By[i] = 1;
      //CT->Bz[i] = 0;
    }
    else{
      CT->Bx[i] = 0;
      CT->By[i] = 0;
      CT->Bz[i] = 0;
    }

    //printf("%f,%f,%f, %f,%f,%f\n", EM_ind[0], EM_ind[1], EM_ind[2], CT->Bx[i], CT->By[i], CT->Bz[i]);
  }

  return 0;
}
