/*
This file is part of the MCsquare software
Copyright © 2016-2017 Université catholique de Louvain (UCL)
All rights reserved.

The MCsquare software has been developed by Kevin Souris from UCL in the context of a collaboration with IBA s.a.
Each use of this software must be attributed to Université catholique de Louvain (UCL, Louvain-la-Neuve). Any other additional authorizations may be asked to LTTO@uclouvain.be.
The MCsquare software is released under the terms of the open-source Apache 2.0 license. Anyone can use or modify the code provided that the Apache 2.0 license conditions are met. See the Apache 2.0 license for more details https://www.apache.org/licenses/LICENSE-2.0
The MCsquare software is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
*/

#include <stdio.h>
#include <locale.h>
#include <time.h>
#include <wchar.h>

#include "include/define.h"
#include "include/struct.h"
#include "include/data_config.h"
#include "include/data_materials.h"
#include "include/data_ct.h"
#include "include/data_4D.h"
#include "include/data_ct_penelope.h"
#include "include/data_mhd.h"
#include "include/data_ct_mhd.h"
#include "include/data_contours.h"
#include "include/data_beam_model.h"
#include "include/compute_4D.h"
#include "include/compute_simulation.h"
#include "include/compute_simulation_beamlet.h"
#include "include/compute_treatment_uncertainties.h"
#include "include/compute_random.h"
#include "include/compute_beam_model.h"
#include "include/compute_math.h"
#include "include/compute_range_shifter.h"
#include "include/compute_scenario_simulation.h"
#include "include/sparseMat.h"
#include "include/pySparseMat.h"

//#include <unistd.h>

typedef int32_t I;
typedef float F;


int computeBeamletsSparseMat(char* configFile, I** Ap, I** Ai, F** Ax, I* nnz, I* columns);
int computeBeamlets(char* configFile,
  F ***rowVal,
  I ***rowIndex,
  I ***rowIndexContNb,
  I **rowIndexLen,
  I **colIndex,
  I *columns);
int _computeBeamlets(char* configFile, sparseMatrix **resultData);  
  

void freeSparseMat(sparseMatrix *resultData) {
  for (I i=0; i<resultData->columns; i++) {    
    free((resultData->rowVal)[i]);
    free((resultData->rowIndex)[i]);
    free((resultData->rowIndexContNb)[i]);
  }
  
  free(resultData->rowIndexLen);
  free(resultData->colIndex);
  free(resultData->_rowValLen);
}


int computeBeamletsSparseMat(char* configFile, I** Ap, I** Ai, F** Ax, I* nnz, I* columns) {
  sparseMatrix *resultData;
  _computeBeamlets(configFile, &resultData);
  
  double time_start = omp_get_wtime();
  csc_matrix *csc_mat = fromSparseMat(resultData);
  double time_end = omp_get_wtime();
  printf("Output matrix computation time: %f s \n", (time_end-time_start));
  
  *Ap = csc_mat->Ap;
  *Ai = csc_mat->Ai;
  *Ax = csc_mat->Ax;
  *nnz = csc_mat->nnz;
  *columns = csc_mat->columns;
   
  freeSparseMat(resultData); 
  free(resultData);
  
  free(csc_mat);
}


int computeBeamlets(char* configFile,
  F ***rowVal,
  I ***rowIndex,
  I ***rowIndexContNb,
  I **rowIndexLen,
  I **colIndex,
  I *columns) {
  
  sparseMatrix *resultData;
  _computeBeamlets(configFile, &resultData);
  
  *rowVal = resultData->rowVal;
  *rowIndex = resultData->rowIndex;
  *rowIndexContNb = resultData->rowIndexContNb;
  *rowIndexLen = resultData->rowIndexLen;
  *colIndex = resultData->colIndex;
  *columns = resultData->columns;
  
  //free(resultData->_rowValLen);
  //free(resultData);  
}
  
int _computeBeamlets(char* configFile, sparseMatrix **resultData){
  
  printf("You are running MCsquare from shared library\n");
  
  setlocale(LC_ALL, "en_US.UTF-8");

  //////////////////////
  // Initialisation
  //////////////////////

  //Parse configuration file
  DATA_config config;
  int error = Parse_Config(&config, configFile);

  if(error != 0) return 1;
  //display_config(&config);

  config.timestamp = time(NULL);

  if(config.Num_Threads == 0) config.Num_Threads = omp_get_num_procs();
  else if(config.Num_Threads > omp_get_num_procs()){
    printf("\n Warning: Num_Threads is set to %u but only %u processing units are available\n\n", config.Num_Threads, omp_get_num_procs());
  }

  omp_set_num_threads(config.Num_Threads);
  double time_start = omp_get_wtime();

  if(config.Robustness_Mode == 1 && config.Simu_4D_Mode == 1 && (config.Systematic_Amplitude_Error != 0.0 || config.Random_Amplitude_Error != 0.0) && config.Field_type != 1){
    printf("\nError: Velocity fields are required to simulate variation of breathing amplitude!\n");
    return 1;
  }
  if(config.Robustness_Mode == 1 && config.Simu_4D_Mode == 1 && (config.Systematic_Amplitude_Error != 0.0 || config.Random_Amplitude_Error != 0.0) && config.Create_4DCT_from_Ref == 0){
    printf("\nError: Generating 4D-CT from reference image is required to simulate variation of breathing amplitude!\n");
    return 1;
  }

  DATA_4D_Fields *Fields = NULL; // No deformation fields

  // Import CT image(s)
  DATA_CT **CT_phases = NULL;
  DATA_CT *ct = NULL;
	// 3D mode
  //ct = Read_PENCT(config.CT_File);
  ct = Read_CT_MHD(&config);
  if(ct == NULL) return 1;
  config.Num_4DCT_phases = 1;

  // check scoring grid
  if(config.Independent_scoring_grid == 1){
  /*
    VAR_COMPUTE Offset_x = config.Scoring_origin[0] - ct->Origin[0];
    VAR_COMPUTE Offset_y = config.Scoring_origin[1] - ct->Origin[1];
    VAR_COMPUTE Offset_z = config.Scoring_origin[2] - ct->Origin[2];
    VAR_COMPUTE End_x = (config.Scoring_origin[0] + config.Scoring_grid_size[0] * config.Scoring_voxel_spacing[0]) - (ct->Origin[0] + ct->Length[0]);
    VAR_COMPUTE End_y = (config.Scoring_origin[1] + config.Scoring_grid_size[1] * config.Scoring_voxel_spacing[1]) - (ct->Origin[1] + ct->Length[1]);
    VAR_COMPUTE End_z = (config.Scoring_origin[2] + config.Scoring_grid_size[2] * config.Scoring_voxel_spacing[2]) - (ct->Origin[2] + ct->Length[2]);

    if(Offset_x < -1e-4 || Offset_y < -1e-4 || Offset_z < -1e-4 || End_x > 1e-4 || End_y > 1e-4 || End_z > 1e-4){
      printf("\nError: The scoring grid (defined in the configuration file) must be contained inside the CT image!\n");
      if(Offset_x < -1e-4) printf("In x direction, the CT origin coordinate is %f, but the scoring grid coordinate is %f\n", ct->Origin[0], config.Scoring_origin[0]);
      if(Offset_y < -1e-4) printf("In y direction, the CT origin coordinate is %f, but the scoring grid coordinate is %f\n", ct->Origin[1], config.Scoring_origin[1]);
      if(Offset_z < -1e-4) printf("In z direction, the CT origin coordinate is %f, but the scoring grid coordinate is %f\n", ct->Origin[2], config.Scoring_origin[2]);
      if(End_x > 1e-4) printf("In x direction, the CT end at coordinate %f, but the scoring grid end at %f\n", (ct->Origin[0] + ct->Length[0]), (config.Scoring_origin[0] + config.Scoring_grid_size[0] * config.Scoring_voxel_spacing[0]));
      if(End_y > 1e-4) printf("In y direction, the CT end at coordinate %f, but the scoring grid end at %f\n", (ct->Origin[1] + ct->Length[1]), (config.Scoring_origin[1] + config.Scoring_grid_size[1] * config.Scoring_voxel_spacing[1]));
      if(End_z > 1e-4) printf("In z direction, the CT end at coordinate %f, but the scoring grid end at %f\n", (ct->Origin[2] + ct->Length[2]), (config.Scoring_origin[2] + config.Scoring_grid_size[2] * config.Scoring_voxel_spacing[2]));
      return 1;
    }
    */

    if(config.Compute_DVH == 1){
      printf("\nError: The computation of DVH is not compatible yet with the use of independent scoring grid!\n");
      return 1;
    }
    
    if(config.Dose_weighting_algorithm == 1){
      printf("\nError: The mass weighting algorithm is not implemented yet! Change to volume weighting.\n");
      return 1;
    }
	
  }

  //Display_Density_conversion_data(ct);
  //Display_Material_conversion_data(ct);


  // Import material database
  Materials *material = Init_materials(&config.Num_Materials, &config.Num_Components, &config);
  if(material == NULL){
    if(config.Simu_4D_Mode == 0) Free_CT_DATA(ct);
    else{
	Free_4DCT(CT_phases, config.Num_4DCT_phases);
	if(config.Dose_4D_Accumulation == 1) Free_4D_Fields(Fields);
    }
    Free_Materials_DATA(material, config.Num_Materials);
    return 1;
  }

  machine_parameters machine;
  error = read_machine_parameters(config.BDL_machine, &machine);
  if(error != 0) return 1;
//  display_machine_parameters(&machine);

  // Import PBS plan
  plan_parameters *plan = read_plan_parameters(config.BDL_plan, &config, &machine);
  if(plan == NULL){
    if(config.Simu_4D_Mode == 0) Free_CT_DATA(ct);
    else{
	Free_4DCT(CT_phases, config.Num_4DCT_phases);
	if(config.Dose_4D_Accumulation == 1) Free_4D_Fields(Fields);
    }
    Free_Materials_DATA(material, config.Num_Materials);
    Free_Plan_Parameters(plan);
    return 1;
  }
  if(config.Export_Beam_dose == 1) config.Num_Primaries = (unsigned long)config.Num_Primaries / plan->NumberOfFields;
//  display_plan_parameters(plan);

  error = Init_RangeShifter_Data(plan, &machine, material, &config);
  if(error == 1){
    if(config.Simu_4D_Mode == 0) Free_CT_DATA(ct);
    else{
	Free_4DCT(CT_phases, config.Num_4DCT_phases);
	if(config.Dose_4D_Accumulation == 1) Free_4D_Fields(Fields);
    }
    Free_Materials_DATA(material, config.Num_Materials);
    Free_Plan_Parameters(plan);
    return 1;
  }
  Display_RangeShifter_Data(plan, &machine, material);


  // Export density map
  char file_path[200];
  int a;
  if(config.Densities_Output == 1){
    if(config.Simu_4D_Mode == 0){
      sprintf(file_path, "%sDensities.mhd", config.Output_Directory);
      export_MHD_image(file_path, ct->GridSize, ct->VoxelLength, ct->Origin, ct->density);
    }
    else{
      sprintf(file_path, "%sDensities_ref.mhd", config.Output_Directory);
      export_MHD_image(file_path, ct->GridSize, ct->VoxelLength, ct->Origin, ct->density);
      for(a=0; a <config.Num_4DCT_phases; a++){
        sprintf(file_path, "%sDensities_%d.mhd", config.Output_Directory,a);
      	export_MHD_image(file_path, CT_phases[a]->GridSize, CT_phases[a]->VoxelLength, ct->Origin, CT_phases[a]->density);
      }
    }
  }

  // Export material map
  if(config.Materials_Output == 1){
    int o;
    VAR_SCORING *mat = (VAR_SCORING*)malloc(ct->Nbr_voxels * sizeof(VAR_SCORING));
    if(config.Simu_4D_Mode == 0){
      for(o=0; o<ct->Nbr_voxels; o++){ mat[o] = (VAR_SCORING)ct->material[o]; }
      sprintf(file_path, "%sMaterials_out.mhd", config.Output_Directory);
      export_MHD_image(file_path, ct->GridSize, ct->VoxelLength, ct->Origin, mat);
    }
    else{
      for(a=0; a <config.Num_4DCT_phases; a++){
	for(o=0; o<CT_phases[a]->Nbr_voxels; o++){ mat[o] = (VAR_SCORING)CT_phases[a]->material[o]; }
        sprintf(file_path, "%sMaterials_out_%d.mhd", config.Output_Directory,a);
      	export_MHD_image(file_path, CT_phases[a]->GridSize, CT_phases[a]->VoxelLength, CT_phases[a]->Origin, mat);
      }
    }
    free(mat);
  }


  //////////////////////
  // Start computation
  //////////////////////

  config.Current_fraction = plan->NumberOfFractions;
  config.Fraction_accumulation = 0;

  if(config.Robustness_Mode == 0){	// Not Robustness_Mode

    double time_init = omp_get_wtime();
    printf("\nInitialization time: %f s \n\n", (time_init-time_start));

    config.Current_scenario_type = Regular;
    config.Current_Systematic_setup[0] = 0.0;
    config.Current_Systematic_setup[1] = 0.0;
    config.Current_Systematic_setup[2] = 0.0;
    config.Current_Random_setup[0] = 0.0;
    config.Current_Random_setup[1] = 0.0;
    config.Current_Random_setup[2] = 0.0;
    config.Current_Range_error = 0.0;
    config.Current_Systematic_amplitude = 0.0;
    config.Current_Random_amplitude = 0.0;
    config.Current_Breathing_amplitude = 1.0;
    strcpy(config.output_robustness_suffix, "");
    config.Current_Systematic_period = 0.0;
    config.Current_Random_period = 0.0;
    config.Current_Breathing_period = config.Breathing_period;
    for(a=0; a < plan->NumberOfFields; a++) config.Current_init_delivery_points[a] = 0.0;

    
    printf("Instantiating sparse matrix for %d spots\n", config.TotalNbrSpots);
    *resultData = instantiate_empty(config.TotalNbrSpots);
    Scenario_simulation(&config, material, ct, CT_phases, plan, &machine, Fields, *resultData);
    

    double time_end = omp_get_wtime();
    printf("Total computation time: %f s \n", (time_end-time_start));
  }


  else{ // Robustness Mode
  }



  //////////////////////
  // Clean Memory
  //////////////////////


  if(config.Simu_4D_Mode == 0) Free_CT_DATA(ct);
  else{
	Free_4DCT(CT_phases, config.Num_4DCT_phases);
	if(config.Dose_4D_Accumulation == 1 || config.Create_4DCT_from_Ref == 1) Free_4D_Fields(Fields);
  }
  Free_Materials_DATA(material, config.Num_Materials);
  Free_Plan_Parameters(plan);
  Free_Machine_Parameters(&machine);
  Free_all_structs(&config.StructList);

  return 0;
}
