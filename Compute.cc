#include "defs.h"
#include "Cell.h"
#include "Compute.h"
#include "physics.h"
#include <algorithm>
using std::swap;

//compute - Default constructor
Compute::Compute() : stepCount(1) {
  energy[0] = energy[1] = 0;
  usesAtSync = true;
#if 1
  setm1 = setm2 = 0;
  x1 = y1 = z1 = x2 = y2 = z2 = -1;
#endif
}

Compute::Compute(CkMigrateMessage *msg): CBase_Compute(msg)  { 
  usesAtSync = true;
  setm1 = setm2 = 0;
  x1 = y1 = z1 = x2 = y2 = z2 = -1;
  delete msg;
}

//interaction within a cell
void Compute::selfInteract(ParticleDataMsg *msg){
  double energyP = 0;
  std::vector<vec3> force1;

  energyP = calcInternalForces(msg, stepCount, force1);

  //energy assignment only in begining and end
  if (stepCount == 1) energy[0] = energyP;
  else if (stepCount == finalStepCount) energy[1] = energyP;

  //CkPrintf("\nSize = %d", msg->lengthAll);
#if 1
  if(!setm1) {
    x1 = msg->x;
    y1 = msg->y;
    z1 = msg->z;
    setm1 = 1;
  }
#endif
  cellArray(x1,y1,z1).fake_reduction(&force1[0], msg->lengthAll); 
  //contribute to force reduction
  //CkGetSectionInfo(mcast1, msg);
//  CkCallback cb1(CkReductionTarget(Cell,reduceForces), cellArray);//(msg->x, msg->y, msg->z));
  //contribute(sizeof(vec3)*msg->lengthAll, &force1[0], CkReduction::sum_double, cb1);
  //CProxySection_Compute::contribute(sizeof(vec3)*msg->lengthAll, &force1[0], CkReduction::sum_double, mcast1);

  delete msg;
}

//interaction between two cells
void Compute::interact(ParticleDataMsg *msg1, ParticleDataMsg *msg2){
#if 1
  if(!setm1) {
    x1 = msg1->x;
    y1 = msg1->y;
    z1 = msg1->z;
    setm1 = 1;
  }
  if(!setm2) {
    x2 = msg2->x;
    y2 = msg2->y;
    z2 = msg2->z;
    setm2 = 1;
  }
#endif
/*
  CkPrintf("\n[%d][%d][%d][%d][%d][%d] recv msg from cell[%d][%d][%d], cell[%d][%d][%d]",
                                                        thisIndex.x1, thisIndex.y1, thisIndex.z1, 
                                                        thisIndex.x2, thisIndex.y2, thisIndex.z2,
                                                        msg1->x, msg1->y, msg1->z,
                                                        msg2->x, msg2->y, msg2->z);
*/
  CkSectionInfo *handleA = &mcast1, *handleB = &mcast2;
  if (msg2->x * cellArrayDimY * cellArrayDimZ + msg2->y * cellArrayDimZ + msg2->z <
      msg1->x * cellArrayDimY * cellArrayDimZ + msg1->y * cellArrayDimZ + msg1->z)
    swap(handleA, handleB);

  std::vector<vec3> force1, force2;
  double energyP = calcPairForces(msg1, msg2, stepCount, force1, force2);

  //energy assignment only in begining and end
  if (stepCount == 1) energy[0] = energyP;
  else if (stepCount == finalStepCount) energy[1] = energyP;

  cellArray(x1,y1,z1).fake_reduction(&force1[0], msg1->lengthAll);
  cellArray(x2,y2,z2).fake_reduction(&force2[0], msg2->lengthAll);
  //contribute to force reduction
  CkGetSectionInfo(*handleA, msg1);
//  CProxySection_Compute::contribute(sizeof(vec3)*msg1->lengthAll, &force1[0], CkReduction::sum_double, *handleA);
  CkGetSectionInfo(*handleB, msg2);
//  CProxySection_Compute::contribute(sizeof(vec3)*msg2->lengthAll, &force2[0], CkReduction::sum_double, *handleB);
//  CkCallback cb1(CkReductionTarget(Cell,reduceForces), cellArray);//(msg1->x, msg1->y, msg1->z));
  //contribute(sizeof(vec3)*msg1->lengthAll, &force1[0], CkReduction::sum_double, cb1);
//  CkCallback cb2(CkReductionTarget(Cell,reduceForces), cellArray);//(msg2->x, msg2->y, msg2->z));
  //contribute(sizeof(vec3)*msg1->lengthAll, &force2[0], CkReduction::sum_double, cb2);
  delete msg1;
  delete msg2;
}

//pack important information if I am moving
void Compute::pup(PUP::er &p) {
  CBase_Compute::pup(p);
  __sdag_pup(p);
  p | stepCount;
#if 1
  p | setm1;
  p | setm2;
  p | x1;
  p | y1;
  p | z1;
  p | x2;
  p | y2;
  p | z2;
#endif
//  p | mcast1;
//  p | mcast2;
  PUParray(p, energy, 2);
/*
  if (p.isUnpacking() && CkInRestarting()) {
    mcast1.set_redNo(0); 
    mcast2.set_redNo(0);
  }
*/
}
