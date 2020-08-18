/*
This file is part of the MCsquare software
Copyright © 2016-2017 Université catholique de Louvain (UCL)
All rights reserved.

The MCsquare software has been developed by Kevin Souris from UCL in the context of a collaboration with IBA s.a.
Each use of this software must be attributed to Université catholique de Louvain (UCL, Louvain-la-Neuve). Any other additional authorizations may be asked to LTTO@uclouvain.be.
The MCsquare software is released under the terms of the open-source Apache 2.0 license. Anyone can use or modify the code provided that the Apache 2.0 license conditions are met. See the Apache 2.0 license for more details https://www.apache.org/licenses/LICENSE-2.0
The MCsquare software is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
*/


#include "include/data_scenario_simulation.h"


void write_scenario_config(DATA_config *config, plan_parameters *plan, char *file_path, int random_sampling){

  int f;

  FILE *file_hdl = NULL;
  file_hdl = fopen(file_path, "a");
  
  if(random_sampling == 1){
	fprintf(file_hdl, "Scenario (%d/%d): ", config->Current_scenario, config->TotalNumScenarios);
	fprintf(file_hdl, "Systematic_Setup(%.2f %.2f %.2f mm) ", 10*config->Current_Systematic_setup[0], 10*config->Current_Systematic_setup[1], 10*config->Current_Systematic_setup[2]);
	fprintf(file_hdl, "Random_Setup(%.2f %.2f %.2f mm) ", 10*config->Current_Random_setup[0], 10*config->Current_Random_setup[1], 10*config->Current_Random_setup[2]);
	fprintf(file_hdl, "Systematic_Range(%+.2f %%) ", config->Current_Range_error);
	if(config->Simu_4D_Mode == 1) fprintf(file_hdl, "Motion_amplitude(%.1f %%) ", 100*config->Current_Breathing_amplitude);
	if(config->Simu_4D_Mode == 1 && config->Dose_4D_Accumulation == 0) fprintf(file_hdl, "4D_phase(%.1d) ", config->Current_4D_phase+1);
	if(config->Dynamic_delivery == 1){
	  fprintf(file_hdl, "Motion_period(%.1f s) ", config->Current_Breathing_period);
	  fprintf(file_hdl, "Start_delivery(");
	  for(f=0;f<plan->NumberOfFields;f++) fprintf(file_hdl, "%.1f%% ", 100*config->Current_init_delivery_points[f]);
	  fprintf(file_hdl, "period) ");
	}
	fprintf(file_hdl, "\n");
  }
  else{
	fprintf(file_hdl, "Scenario (%d/%d): ", config->Current_scenario, config->TotalNumScenarios);
	fprintf(file_hdl, "Systematic_Setup(%.3f %.3f %.3f mm) ", 10*config->Current_Systematic_setup[0], 10*config->Current_Systematic_setup[1], 10*config->Current_Systematic_setup[2]);
	fprintf(file_hdl, "Random_Setup(%.3f %.3f %.3f mm) ", 10*config->Current_Random_setup[0], 10*config->Current_Random_setup[1], 10*config->Current_Random_setup[2]);
	fprintf(file_hdl, "Systematic_Range(%.2f %%)\n", config->Current_Range_error);
  }
  
  fclose(file_hdl);

}



FILE* init_scenarios_from_file(DATA_config *config, plan_parameters *plan, char *file_path){

  FILE *file_hdl = NULL;
  file_hdl = fopen(file_path, "r");
  if(file_hdl == NULL) return NULL;
  
  char read[500], *read_token, *save_token;
  int i, NumFractions=0, NumScenarios=1;
  
  while (fgets(read, 500, file_hdl) != NULL){
    read_token = strtok_r(read, "=:\t\r\n", &save_token);
    if(read_token == NULL) continue;
    
    if(strcmp(read_token, "Systematic Setup Error ") == 0){
      printf("Systematic Setup Error: ");
      for(i=0; i<3; i++){
        read_token = strtok_r(NULL, " \t\r\n", &save_token);
	    if(!isUnsignedFloat(read_token)){
	      printf("\n Error: \"%s\" is not a valid value for \"Systematic Setup Error\" in file \"%s\"\n\n", read_token, file_path);
	      fclose(file_hdl);
	      return NULL;
	    }
	    else{
          printf("%s ", read_token);
	      config->Systematic_Setup_Error[i] = (VAR_DATA)atof(read_token);
	    }
	  }
      printf("cm\n");
      continue;
    }
    
    if(strcmp(read_token, "Random Setup Error ") == 0){
      printf("Random Setup Error: ");
      for(i=0; i<3; i++){
        read_token = strtok_r(NULL, " \t\r\n", &save_token);
	    if(!isUnsignedFloat(read_token)){
	      printf("\n Error: \"%s\" is not a valid value for \"Random Setup Error\" in file \"%s\"\n\n", read_token, file_path);
	      fclose(file_hdl);
	      return NULL;
	    }
	    else{
          printf("%s ", read_token);
	      config->Random_Setup_Error[i] = (VAR_DATA)atof(read_token);
	    }
	  }
      printf("cm\n");
      continue;
    }
    
    if(strcmp(read_token, "Systematic Range Error ") == 0){
      printf("Systematic Range Error: ");
      read_token = strtok_r(NULL, " \t\r\n", &save_token);
      if(!isUnsignedFloat(read_token)){
	    printf("\n Error: \"%s\" is not a valid value for \"Systematic Range Error\" in file \"%s\"\n\n", read_token, file_path);
	    fclose(file_hdl);
	    return NULL;
	  }
	  else{
        printf("%s ", read_token);
	    config->Systematic_Range_Error = (VAR_DATA)atof(read_token);
	  }
      printf("%%\n");
      continue;
    }
    
    if(strcmp(read_token, "Systematic motion amplitude error ") == 0){
      printf("Systematic motion amplitude error: ");
      read_token = strtok_r(NULL, " \t\r\n", &save_token);
      if(!isUnsignedFloat(read_token)){
	    printf("\n Error: \"%s\" is not a valid value for \"Systematic motion amplitude error\" in file \"%s\"\n\n", read_token, file_path);
	    fclose(file_hdl);
	    return NULL;
	  }
	  else{
        printf("%s ", read_token);
	    config->Systematic_Amplitude_Error = (VAR_DATA)atof(read_token);
	  }
      printf("%%\n");
      continue;
    }
    
    if(strcmp(read_token, "Random motion amplitude error ") == 0){
      printf("Random motion amplitude error: ");
      read_token = strtok_r(NULL, " \t\r\n", &save_token);
      if(!isUnsignedFloat(read_token)){
	    printf("\n Error: \"%s\" is not a valid value for \"Random motion amplitude error\" in file \"%s\"\n\n", read_token, file_path);
	    fclose(file_hdl);
	    return NULL;
	  }
	  else{
        printf("%s ", read_token);
	    config->Random_Amplitude_Error = (VAR_DATA)atof(read_token);
	  }
      printf("%%\n");
      continue;
    }
    
    if(strcmp(read_token, "Systematic motion period error ") == 0){
      printf("Systematic motion period error: ");
      read_token = strtok_r(NULL, " \t\r\n", &save_token);
      if(!isUnsignedFloat(read_token)){
	    printf("\n Error: \"%s\" is not a valid value for \"Systematic motion period error\" in file \"%s\"\n\n", read_token, file_path);
	    fclose(file_hdl);
	    return NULL;
	  }
	  else{
        printf("%s ", read_token);
	    config->Systematic_Period_Error = (VAR_DATA)atof(read_token);
	  }
      printf("%%\n");
      continue;
    }
    
    if(strcmp(read_token, "Random motion period error ") == 0){
      printf("Random motion period error: ");
      read_token = strtok_r(NULL, " \t\r\n", &save_token);
      if(!isUnsignedFloat(read_token)){
	    printf("\n Error: \"%s\" is not a valid value for \"Random motion period error\" in file \"%s\"\n\n", read_token, file_path);
	    fclose(file_hdl);
	    return NULL;
	  }
	  else{
        printf("%s ", read_token);
	    config->Random_Period_Error = (VAR_DATA)atof(read_token);
	  }
      printf("%%\n");
      continue;
    }
    
    read_token = strtok_r(read, "(", &save_token);
    
    if(strcmp(read_token, "Scenario ") == 0){
      read_token = strtok_r(NULL, "/", &save_token);
      if(strcmp(read_token, "1") == 0) NumFractions += 1;
      else NumScenarios = atoi(read_token);
    }
  
  }
  
  printf("Number of scenarios: %d\n", NumScenarios);
  config->TotalNumScenarios = NumScenarios;
  printf("Number of fractions: %d\n", NumFractions);
  if(plan->NumberOfFractions != NumFractions){
    printf("\n Error: \"%d\" fractions detected in file \"%s\" don't match with the %d fractions from the treatment plan\n\n", NumFractions, file_path, plan->NumberOfFractions);
    fclose(file_hdl);
    return NULL;
  }
  
  // set the file handle at the beginning of the scenario list:
  rewind(file_hdl);
  while (fgets(read, 500, file_hdl) != NULL){
    read_token = strtok_r(read, "=:\t\r\n", &save_token);
    if(read_token == NULL) continue;
    if(strcmp(read_token, "Uncertainty scenarios") == 0){
      fgets(read, 500, file_hdl);
      break;
    }
  }
  
  return file_hdl;
  
}


void set_scenario_from_file(DATA_config *config, FILE *file_hdl){
  
  char read[500], *read_token, *save_token;
  int i;
  
  while (fgets(read, 500, file_hdl) != NULL){
    read_token = strtok_r(read, "(", &save_token);
    if(strcmp(read_token, "Scenario ") == 0) break;
  }
  
  while(1){
    read_token = strtok_r(NULL, " \t(\n", &save_token);
    if(read_token == NULL) break;
    
    if(strcmp(read_token, "Systematic_Setup") == 0){
      for(i=0; i<3; i++){
        read_token = strtok_r(NULL, " \t\r\n", &save_token);
	    if(!isFloat(read_token)) printf("\n Warning: \"%s\" is not a valid value for \"Systematic_Setup\" in robustness scenario file.\n Previous value is kept for the simulation.\n", read_token);
	    else config->Current_Systematic_setup[i] = (VAR_DATA)atof(read_token)/10;
	  }
	  continue;
	}
	
    if(strcmp(read_token, "Random_Setup") == 0){
      for(i=0; i<3; i++){
        read_token = strtok_r(NULL, " \t\r\n", &save_token);
	    if(!isFloat(read_token)) printf("\n Warning: \"%s\" is not a valid value for \"Random_Setup\" in robustness scenario file.\n Previous value is kept for the simulation.\n", read_token);
	    else config->Current_Random_setup[i] = (VAR_DATA)atof(read_token)/10;
	  }
	  continue;
	}
	
    if(strcmp(read_token, "Systematic_Range") == 0){
      read_token = strtok_r(NULL, " \t\r\n", &save_token);
	  if(!isFloat(read_token)) printf("\n Warning: \"%s\" is not a valid value for \"Systematic_Range\" in robustness scenario file.\n Previous value is kept for the simulation.\n", read_token);
	  else config->Current_Range_error = (VAR_DATA)atof(read_token);
	  continue;
	}
  }
  
}


