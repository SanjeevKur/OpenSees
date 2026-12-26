/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
**                                                                    **
** (C) Copyright 1999, The Regents of the University of California    **
** All Rights Reserved.                                               **
**                                                                    **
** Commercial use of this program without express permission of the   **
** University of California, Berkeley, is strictly prohibited.  See   **
** file 'COPYRIGHT'  in main directory for information on usage and   **
** redistribution,  and for a DISCLAIMER OF ALL WARRANTIES.           **
**                                                                    **
** Developed by:                                                      **
**   Frank McKenna (fmckenna@ce.berkeley.edu)                         **
**   Gregory L. Fenves (fenves@ce.berkeley.edu)                       **
**   Filip C. Filippou (filippou@ce.berkeley.edu)                     **
**                                                                    **
** ****************************************************************** */
                                                                        
// $Revision: 1.2 $
// $Date: 2003-02-14 23:00:57 $
// $Source: /usr/local/cvs/OpenSees/SRC/domain/groundMotion/InterpolatedGroundMotion.cpp,v $
                                                                        
                                                                        
// File: ~/earthquake/InterpolatedGroundMotion.C
// 
// Written: fmk 
// Created: 11/00
// Revision: A
//
// Description: This file contains the class definition for 
// InterpolatedGroundMotion. 
//
// What: "@(#) InterpolatedGroundMotion.C, revA"

#include <InterpolatedGroundMotion.h>
#include <stdlib.h>
#include <math.h>
#include <classTags.h>
#include <Vector.h>
#include <Channel.h>

InterpolatedGroundMotion::InterpolatedGroundMotion()
:GroundMotion(GROUND_MOTION_TAG_InterpolatedGroundMotion),
 theMotions(0), factors(0),
 destroyMotions(0), data(3), deltaPeak(0.0)
{
    
}

InterpolatedGroundMotion::InterpolatedGroundMotion(GroundMotion **groundMotions, 
						   const Vector &fact,
						   bool destroyMotions,
						   double dT)
:GroundMotion(GROUND_MOTION_TAG_InterpolatedGroundMotion),
 theMotions(0), factors(0),
 destroyMotions(0), data(3), deltaPeak(dT)
{
  factors = new Vector(fact);
  theMotions = new GroundMotion *[fact.Size()];

  for (int i=0; i<fact.Size(); i++)
      theMotions[i] = groundMotions[i];
  
  if (destroyMotions == true)
    destroyMotions = 1;


}


InterpolatedGroundMotion::~InterpolatedGroundMotion()
{
  if (destroyMotions == 1) {
      for (int i=0; i<factors->Size(); i++)
	  delete theMotions[i];
  }  
  
  delete [] theMotions;
  delete factors;
}
int
InterpolatedGroundMotion::deriveAccelSeries()
{
  int result = 0;
  int numMotions = factors->Size();
  for (int i = 0; i < numMotions; i++) {
    if (theMotions[i]->deriveAccelSeries() != 0)
      result = -1;
  }

  return result;
}



double 
InterpolatedGroundMotion::getDuration(void)
{
  double value = 0.0;
  int numMotions = factors->Size();
  for (int i=0; i<numMotions; i++) {
      double motionValue = theMotions[i]->getDuration();
      if (motionValue > value)
	  value = motionValue;
  }
  return value;
}

double 
InterpolatedGroundMotion::getPeakAccel(void)
{
  // the largest magnitude at every deltaPeak up to the last point (the end
  // within the bound of the running sum; the loop stopped before it, and
  // took no absolute value, so a negative peak was missed)
  double value = 0.0;
  if (deltaPeak <= 0.0)
    return value;
  double duration = this->getDuration();
  double time = 0.0, bound = 0.0;
  while (!TimeSeries::isAfter(time, duration, bound)) {
    double accel = fabs(this->getAccelAt(time, bound));
    if (accel > value)
      value = accel;
    time += deltaPeak;
    bound += TimeSeries::roundingOfSum(time);
  }
  return value;
}

double 
InterpolatedGroundMotion::getPeakVel(void)
{
  // as getPeakAccel
  double value = 0.0;
  if (deltaPeak <= 0.0)
    return value;
  double duration = this->getDuration();
  double time = 0.0, bound = 0.0;
  while (!TimeSeries::isAfter(time, duration, bound)) {
    double accel = fabs(this->getVelAt(time, bound));
    if (accel > value)
      value = accel;
    time += deltaPeak;
    bound += TimeSeries::roundingOfSum(time);
  }
  return value;
}

double 
InterpolatedGroundMotion::getPeakDisp(void)
{
  // as getPeakAccel
  double value = 0.0;
  if (deltaPeak <= 0.0)
    return value;
  double duration = this->getDuration();
  double time = 0.0, bound = 0.0;
  while (!TimeSeries::isAfter(time, duration, bound)) {
    double accel = fabs(this->getDispAt(time, bound));
    if (accel > value)
      value = accel;
    time += deltaPeak;
    bound += TimeSeries::roundingOfSum(time);
  }
  return value;
}

double 
InterpolatedGroundMotion::getAccel(double time)
{
  return this->getAccelAt(time, 0.0);
}

double
InterpolatedGroundMotion::getAccelAt(double time, double timeTolerance)
{
  if (TimeSeries::isBefore(time, 0.0, timeTolerance))
    return 0.0;

  double value = 0.0;
  int numMotions = factors->Size();
  for (int i=0; i<numMotions; i++) {
      value += (*factors)(i) * theMotions[i]->getAccelAt(time, timeTolerance);
  }

  return value;

}

double
InterpolatedGroundMotion::getVel(double time)
{
  return this->getVelAt(time, 0.0);
}

double
InterpolatedGroundMotion::getVelAt(double time, double timeTolerance)
{
  if (TimeSeries::isBefore(time, 0.0, timeTolerance))
    return 0.0;

  double value = 0.0;
  int numMotions = factors->Size();
  for (int i=0; i<numMotions; i++) {
      value += (*factors)(i) * theMotions[i]->getVelAt(time, timeTolerance);
  }


  return value;
}

double
InterpolatedGroundMotion::getDisp(double time)
{
  return this->getDispAt(time, 0.0);
}

double
InterpolatedGroundMotion::getDispAt(double time, double timeTolerance)
{
  if (TimeSeries::isBefore(time, 0.0, timeTolerance))
    return 0.0;

  double value = 0.0;
  int numMotions = factors->Size();
  for (int i=0; i<numMotions; i++) {
      value += (*factors)(i) * theMotions[i]->getDispAt(time, timeTolerance);
  }

  return value;
}

const Vector &
InterpolatedGroundMotion::getDispVelAccel(double time)
{
  return this->getDispVelAccelAt(time, 0.0);
}

const Vector &
InterpolatedGroundMotion::getDispVelAccelAt(double time, double timeTolerance)
{
  if (TimeSeries::isBefore(time, 0.0, timeTolerance)) {
    data(0) = 0.0;
    data(1) = 0.0;
    data(2) = 0.0;
    return data;
  }

  data.Zero();
  static Vector motionData(3);

  int numMotions = factors->Size();
  for (int i=0; i<numMotions; i++) {
      motionData = theMotions[i]->getDispVelAccelAt(time, timeTolerance);
      motionData *= (*factors)(i);
      data += motionData;
  }
  
  return data;
}


int 
InterpolatedGroundMotion::sendSelf(int commitTag, Channel &theChannel)
{
  opserr << "InterpolatedGroundMotion::sendSelf() -- not yet implemented" << endln;
  return -1;
}


int 
InterpolatedGroundMotion::recvSelf(int commitTag, Channel &theChannel,
				   FEM_ObjectBroker &theBroker)
{
  opserr << "InterpolatedGroundMotion::recvSelf() -- not yet implemented" << endln;
  return -1;
}



