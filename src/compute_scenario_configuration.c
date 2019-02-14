/*
This file is part of the MCsquare software
Copyright © 2016-2017 Université catholique de Louvain (UCL)
All rights reserved.

The MCsquare software has been developed by Kevin Souris from UCL in the context of a collaboration with IBA s.a.
Each use of this software must be attributed to Université catholique de Louvain (UCL, Louvain-la-Neuve). Any other additional authorizations may be asked to LTTO@uclouvain.be.
The MCsquare software is released under the terms of the open-source Apache 2.0 license. Anyone can use or modify the code provided that the Apache 2.0 license conditions are met. See the Apache 2.0 license for more details https://www.apache.org/licenses/LICENSE-2.0
The MCsquare software is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
*/


#include "include/compute_scenario_configuration.h"


void Scenarios_selection_config1(DATA_config *config, Materials *material, DATA_CT *ct, DATA_CT **CT_phases, plan_parameters *plan, machine_parameters *machine, DATA_4D_Fields *Fields, char *file_path){

  int r, setup_x, setup_y, setup_z;
  FILE *file_hdl = NULL;
  VAR_COMPUTE norm;

  config->TotalNumScenarios = 81;
  config->Current_scenario = 0;
  config->Current_scenario_type = Uncertainty;

  config->Current_Random_setup[0] = config->Random_Setup_Error[0];
  config->Current_Random_setup[1] = config->Random_Setup_Error[1];
  config->Current_Random_setup[2] = config->Random_Setup_Error[2];

  for (r=-1; r<=1; r++){
    for (setup_x=-1; setup_x<=1; setup_x++){
      for (setup_y=-1; setup_y<=1; setup_y++){
        for (setup_z=-1; setup_z<=1; setup_z++){

	  config->Current_scenario += 1;

	  // Systematic range error
	  config->Current_Range_error = r * 1.64 * config->Systematic_Range_Error;
	  Density_scaling(ct->Nominal_density, ct->Scaled_density, ct->Nbr_voxels, 1.0 + (config->Current_Range_error * 0.01));
	  ct->density = ct->Scaled_density;

	  // Systematic setup error
	  norm = sqrt((VAR_COMPUTE)setup_x*setup_x + (VAR_COMPUTE)setup_y*setup_y + (VAR_COMPUTE)setup_z*setup_z) + FLT_EPSILON;
	  config->Current_Systematic_setup[0] = setup_x * 2.5 * config->Systematic_Setup_Error[0] / norm;
	  config->Current_Systematic_setup[1] = setup_y * 2.5 * config->Systematic_Setup_Error[1] / norm;
	  config->Current_Systematic_setup[2] = setup_z * 2.5 * config->Systematic_Setup_Error[2] / norm;

	  // log
	  sprintf(config->output_robustness_suffix, "_Scenario_%d-%d", config->Current_scenario, config->TotalNumScenarios);
	  file_hdl = fopen(file_path, "a");
	  fprintf(file_hdl, "Scenario (%d/%d): Systematic_Setup(%.3f %.3f %.3f mm) Random_Setup(%.3f %.3f %.3f mm) Systematic_Range(%.2f %%)\n", config->Current_scenario, config->TotalNumScenarios, 10*config->Current_Systematic_setup[0], 10*config->Current_Systematic_setup[1], 10*config->Current_Systematic_setup[2], 10*config->Current_Random_setup[0], 10*config->Current_Random_setup[1], 10*config->Current_Random_setup[2], config->Current_Range_error);
	  fclose(file_hdl);

	  // run simulation
	  Scenario_simulation(config, material, ct, CT_phases, plan, machine, Fields);
	}
      }
    }
  }
  
}




void Scenarios_selection_config2(DATA_config *config, Materials *material, DATA_CT *ct, DATA_CT **CT_phases, plan_parameters *plan, machine_parameters *machine, DATA_4D_Fields *Fields, char *file_path){

  int r, setup_direction, setup_shift;
  FILE *file_hdl = NULL;

  config->TotalNumScenarios = 21;
  config->Current_scenario = 0;
  config->Current_scenario_type = Uncertainty;

  config->Current_Random_setup[0] = config->Random_Setup_Error[0];
  config->Current_Random_setup[1] = config->Random_Setup_Error[1];
  config->Current_Random_setup[2] = config->Random_Setup_Error[2];

  for (r=-1; r<=1; r++){
    for (setup_direction=0; setup_direction<=2; setup_direction++){
      for (setup_shift=-1; setup_shift<=1; setup_shift++){

        if(setup_shift == 0 && setup_direction != 0) continue;

        config->Current_scenario += 1;

	// Systematic range error
	config->Current_Range_error = r * 1.64 * config->Systematic_Range_Error;
	Density_scaling(ct->Nominal_density, ct->Scaled_density, ct->Nbr_voxels, 1.0 + (config->Current_Range_error * 0.01));
	ct->density = ct->Scaled_density;

	// Systematic setup error
	config->Current_Systematic_setup[0] = 0.0;
	config->Current_Systematic_setup[1] = 0.0;
	config->Current_Systematic_setup[2] = 0.0;
	config->Current_Systematic_setup[setup_direction] = setup_shift * 2.5 * config->Systematic_Setup_Error[setup_direction];

	// log
	sprintf(config->output_robustness_suffix, "_Scenario_%d-%d", config->Current_scenario, config->TotalNumScenarios);
	file_hdl = fopen(file_path, "a");
	fprintf(file_hdl, "Scenario (%d/%d): Systematic_Setup(%.3f %.3f %.3f mm) Random_Setup(%.3f %.3f %.3f mm) Systematic_Range(%.2f %%)\n", config->Current_scenario, config->TotalNumScenarios, 10*config->Current_Systematic_setup[0], 10*config->Current_Systematic_setup[1], 10*config->Current_Systematic_setup[2], 10*config->Current_Random_setup[0], 10*config->Current_Random_setup[1], 10*config->Current_Random_setup[2], config->Current_Range_error);
	fclose(file_hdl);

	// run simulation
	Scenario_simulation(config, material, ct, CT_phases, plan, machine, Fields);

      }
    }
  } 
  
}




void Scenarios_selection_config3(DATA_config *config, Materials *material, DATA_CT *ct, DATA_CT **CT_phases, plan_parameters *plan, machine_parameters *machine, DATA_4D_Fields *Fields, char *file_path){

  VAR_COMPUTE bin_angle, phi1, phi2, phi3;
  FILE *file_hdl = NULL;

  config->TotalNumScenarios = 80;
  config->Current_scenario = 0;
  config->Current_scenario_type = Uncertainty;

  config->Current_Random_setup[0] = config->Random_Setup_Error[0];
  config->Current_Random_setup[1] = config->Random_Setup_Error[1];
  config->Current_Random_setup[2] = config->Random_Setup_Error[2];


  bin_angle = 2*M_PI/8;

  for(phi1 = 0; phi1 <= M_PI+0.01; phi1 += bin_angle){
    for(phi2 = 0; phi2 <= M_PI+0.01; phi2 += bin_angle){
      for(phi3 = 0; phi3 < 2*M_PI-0.01; phi3 += bin_angle){

	if(phi1 == 0 && (phi2 !=0 || phi3 != 0)) continue;
	if(fabs(phi1-M_PI) < 0.01 && (phi2 !=0 || phi3 != 0)) continue;
	if(phi2 == 0 && phi1 !=0 && phi3 != 0) continue;
	if(fabs(phi2-M_PI) < 0.01 && phi1 !=0 && phi3 != 0) continue;

	config->Current_scenario += 1;

	// Systematic range error
	config->Current_Range_error = cos(phi1) * 2.8 * config->Systematic_Range_Error;
	Density_scaling(ct->Nominal_density, ct->Scaled_density, ct->Nbr_voxels, 1.0 + (config->Current_Range_error * 0.01));
	ct->density = ct->Scaled_density;

	// Systematic setup error
	config->Current_Systematic_setup[0] = sin(phi1)*cos(phi2) * 2.8 * config->Systematic_Setup_Error[0];
	config->Current_Systematic_setup[1] = sin(phi1)*sin(phi2)*cos(phi3) * 2.8 * config->Systematic_Setup_Error[1];
	config->Current_Systematic_setup[2] = sin(phi1)*sin(phi2)*sin(phi3) * 2.8 * config->Systematic_Setup_Error[2];

	// log
	sprintf(config->output_robustness_suffix, "_Scenario_%d-%d", config->Current_scenario, config->TotalNumScenarios);
	file_hdl = fopen(file_path, "a");
	fprintf(file_hdl, "Scenario (%d/%d): Systematic_Setup(%.3f %.3f %.3f mm) Random_Setup(%.3f %.3f %.3f mm) Systematic_Range(%.2f %%)\n", config->Current_scenario, config->TotalNumScenarios, 10*config->Current_Systematic_setup[0], 10*config->Current_Systematic_setup[1], 10*config->Current_Systematic_setup[2], 10*config->Current_Random_setup[0], 10*config->Current_Random_setup[1], 10*config->Current_Random_setup[2], config->Current_Range_error);
	fclose(file_hdl);

	// run simulation
	Scenario_simulation(config, material, ct, CT_phases, plan, machine, Fields);

      }
    }
  } 
}




void Scenarios_selection_config4(DATA_config *config, Materials *material, DATA_CT *ct, DATA_CT **CT_phases, plan_parameters *plan, machine_parameters *machine, DATA_4D_Fields *Fields, char *file_path){

  VAR_COMPUTE bin_angle, phi1, phi2, phi3, radius;
  FILE *file_hdl = NULL;

  config->TotalNumScenarios = 160;
  config->Current_scenario = 0;
  config->Current_scenario_type = Uncertainty;

  config->Current_Random_setup[0] = config->Random_Setup_Error[0];
  config->Current_Random_setup[1] = config->Random_Setup_Error[1];
  config->Current_Random_setup[2] = config->Random_Setup_Error[2];


  bin_angle = 2*M_PI/8;

  for(radius = 0.4; radius <= 0.8+0.01; radius += 0.4){
    for(phi1 = 0; phi1 <= M_PI+0.01; phi1 += bin_angle){
      for(phi2 = 0; phi2 <= M_PI+0.01; phi2 += bin_angle){
        for(phi3 = 0; phi3 < 2*M_PI-0.01; phi3 += bin_angle){

	  if(phi1 == 0 && (phi2 !=0 || phi3 != 0)) continue;
	  if(fabs(phi1-M_PI) < 0.01 && (phi2 !=0 || phi3 != 0)) continue;
	  if(phi2 == 0 && phi1 !=0 && phi3 != 0) continue;
	  if(fabs(phi2-M_PI) < 0.01 && phi1 !=0 && phi3 != 0) continue;

	  config->Current_scenario += 1;

	  // Systematic range error
	  config->Current_Range_error = radius * cos(phi1) * 2.8 * config->Systematic_Range_Error;
	  Density_scaling(ct->Nominal_density, ct->Scaled_density, ct->Nbr_voxels, 1.0 + (config->Current_Range_error * 0.01));
	  ct->density = ct->Scaled_density;

	  // Systematic setup error
	  config->Current_Systematic_setup[0] = radius * sin(phi1)*cos(phi2) * 2.8 * config->Systematic_Setup_Error[0];
	  config->Current_Systematic_setup[1] = radius * sin(phi1)*sin(phi2)*cos(phi3) * 2.8 * config->Systematic_Setup_Error[1];
	  config->Current_Systematic_setup[2] = radius * sin(phi1)*sin(phi2)*sin(phi3) * 2.8 * config->Systematic_Setup_Error[2];

	  // log
	  sprintf(config->output_robustness_suffix, "_Scenario_%d-%d", config->Current_scenario, config->TotalNumScenarios);
	  file_hdl = fopen(file_path, "a");
	  fprintf(file_hdl, "Scenario (%d/%d): Systematic_Setup(%.3f %.3f %.3f mm) Random_Setup(%.3f %.3f %.3f mm) Systematic_Range(%.2f %%)\n", config->Current_scenario, config->TotalNumScenarios, 10*config->Current_Systematic_setup[0], 10*config->Current_Systematic_setup[1], 10*config->Current_Systematic_setup[2], 10*config->Current_Random_setup[0], 10*config->Current_Random_setup[1], 10*config->Current_Random_setup[2], config->Current_Range_error);
	  fclose(file_hdl);

	  // run simulation
	  Scenario_simulation(config, material, ct, CT_phases, plan, machine, Fields);
	}
      }
    }
  } 
}




void Scenarios_selection_config5(DATA_config *config, Materials *material, DATA_CT *ct, DATA_CT **CT_phases, plan_parameters *plan, machine_parameters *machine, DATA_4D_Fields *Fields, char *file_path){

  VAR_COMPUTE bin_angle, phi1, phi2, phi3, radius;
  FILE *file_hdl = NULL;

  config->TotalNumScenarios = 160;
  config->Current_scenario = 0;
  config->Current_scenario_type = Uncertainty;

  config->Current_Random_setup[0] = config->Random_Setup_Error[0];
  config->Current_Random_setup[1] = config->Random_Setup_Error[1];
  config->Current_Random_setup[2] = config->Random_Setup_Error[2];


  bin_angle = 2*M_PI/8;

  for(radius = 1.2; radius <= 1.4+0.01; radius += 0.2){
    for(phi1 = 0; phi1 <= M_PI+0.01; phi1 += bin_angle){
      for(phi2 = 0; phi2 <= M_PI+0.01; phi2 += bin_angle){
        for(phi3 = 0; phi3 < 2*M_PI-0.01; phi3 += bin_angle){

	  if(phi1 == 0 && (phi2 !=0 || phi3 != 0)) continue;
	  if(fabs(phi1-M_PI) < 0.01 && (phi2 !=0 || phi3 != 0)) continue;
	  if(phi2 == 0 && phi1 !=0 && phi3 != 0) continue;
	  if(fabs(phi2-M_PI) < 0.01 && phi1 !=0 && phi3 != 0) continue;

	  config->Current_scenario += 1;

	  // Systematic range error
	  config->Current_Range_error = radius * cos(phi1) * 2.8 * config->Systematic_Range_Error;
	  Density_scaling(ct->Nominal_density, ct->Scaled_density, ct->Nbr_voxels, 1.0 + (config->Current_Range_error * 0.01));
	  ct->density = ct->Scaled_density;

	  // Systematic setup error
	  config->Current_Systematic_setup[0] = radius * sin(phi1)*cos(phi2) * 2.8 * config->Systematic_Setup_Error[0];
	  config->Current_Systematic_setup[1] = radius * sin(phi1)*sin(phi2)*cos(phi3) * 2.8 * config->Systematic_Setup_Error[1];
	  config->Current_Systematic_setup[2] = radius * sin(phi1)*sin(phi2)*sin(phi3) * 2.8 * config->Systematic_Setup_Error[2];

	  // log
	  sprintf(config->output_robustness_suffix, "_Scenario_%d-%d", config->Current_scenario, config->TotalNumScenarios);
	  file_hdl = fopen(file_path, "a");
	  fprintf(file_hdl, "Scenario (%d/%d): Systematic_Setup(%.3f %.3f %.3f mm) Random_Setup(%.3f %.3f %.3f mm) Systematic_Range(%.2f %%)\n", config->Current_scenario, config->TotalNumScenarios, 10*config->Current_Systematic_setup[0], 10*config->Current_Systematic_setup[1], 10*config->Current_Systematic_setup[2], 10*config->Current_Random_setup[0], 10*config->Current_Random_setup[1], 10*config->Current_Random_setup[2], config->Current_Range_error);
	  fclose(file_hdl);

	  // run simulation
	  Scenario_simulation(config, material, ct, CT_phases, plan, machine, Fields);
	}
      }
    }
  } 
  
}


void Scenarios_selection_config6(DATA_config *config, Materials *material, DATA_CT *ct, DATA_CT **CT_phases, plan_parameters *plan, machine_parameters *machine, DATA_4D_Fields *Fields, char *file_path){

  int r, setup_direction, setup_shift;
  FILE *file_hdl = NULL;

  config->TotalNumScenarios = 21;
  config->Current_scenario = 0;
  config->Current_scenario_type = Uncertainty;

  config->Current_Random_setup[0] = config->Random_Setup_Error[0];
  config->Current_Random_setup[1] = config->Random_Setup_Error[1];
  config->Current_Random_setup[2] = config->Random_Setup_Error[2];

  for (r=-1; r<=1; r++){
    for (setup_direction=0; setup_direction<=2; setup_direction++){
      for (setup_shift=-1; setup_shift<=1; setup_shift++){

        if(setup_shift == 0 && setup_direction != 0) continue;

        config->Current_scenario += 1;

	// Systematic range error
	config->Current_Range_error = r * 1.24 * config->Systematic_Range_Error;
	Density_scaling(ct->Nominal_density, ct->Scaled_density, ct->Nbr_voxels, 1.0 + (config->Current_Range_error * 0.01));
	ct->density = ct->Scaled_density;

	// Systematic setup error
	config->Current_Systematic_setup[0] = 0.0;
	config->Current_Systematic_setup[1] = 0.0;
	config->Current_Systematic_setup[2] = 0.0;
	config->Current_Systematic_setup[setup_direction] = setup_shift * 2.5 * config->Systematic_Setup_Error[setup_direction];

	// log
	sprintf(config->output_robustness_suffix, "_Scenario_%d-%d", config->Current_scenario, config->TotalNumScenarios);
	file_hdl = fopen(file_path, "a");
	fprintf(file_hdl, "Scenario (%d/%d): Systematic_Setup(%.3f %.3f %.3f mm) Random_Setup(%.3f %.3f %.3f mm) Systematic_Range(%.2f %%)\n", config->Current_scenario, config->TotalNumScenarios, 10*config->Current_Systematic_setup[0], 10*config->Current_Systematic_setup[1], 10*config->Current_Systematic_setup[2], 10*config->Current_Random_setup[0], 10*config->Current_Random_setup[1], 10*config->Current_Random_setup[2], config->Current_Range_error);
	fclose(file_hdl);

	// run simulation
	Scenario_simulation(config, material, ct, CT_phases, plan, machine, Fields);

      }
    }
  } 
  
}



