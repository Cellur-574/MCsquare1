
#include "include/flash.h"

float RSThickness(float energy, float energyMax){
  return energyToRange(energyMax) - energyToRange(energy);
}

float energyToRange(float energy) {
  float alpha[] = {-5.5064, 1.2193, 0.15248, -0.013296};
  
  return (float) exp(alpha[0] + alpha[1]*log(energy) + alpha[2]*pow(log(energy), 2) + alpha[3]*pow(log(energy), 3));
}

