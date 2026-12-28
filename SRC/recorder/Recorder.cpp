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
                                                                        
// $Revision: 1.4 $
// $Date: 2010-04-23 22:47:42 $
// $Source: /usr/local/cvs/OpenSees/SRC/recorder/Recorder.cpp,v $
                                                                        

// Written: fmk 
// Created: 11/98
// Revision: A
//
// Description: This file contains the class implementation for Recorder.
//
// What: "@(#) Recorder.cpp, revA"

#include <Recorder.h>
#include <OPS_Globals.h>
#include <math.h>

int Recorder::lastRecorderTag(0);

Recorder::Recorder(int classTag)
  :MovableObject(classTag), TaggedObject(lastRecorderTag), stepsSinceDue(0)
{
  lastRecorderTag++;
}

bool
Recorder::isDue(double timeStamp, double deltaT, double relDeltaTTol,
		double &nextTimeStampToRecord)
{
  if (deltaT == 0.0)
    return true;

  // every step rounds the time by up to one unit in its last place, and so
  // does the sum that gave the next time
  stepsSinceDue++;
  double time = fabs(timeStamp);
  double rounding = (stepsSinceDue + 1)*(nextafter(time, HUGE_VAL) - time);

  if (timeStamp - nextTimeStampToRecord < -(deltaT*relDeltaTTol + rounding))
    return false;

  nextTimeStampToRecord = timeStamp + deltaT;
  stepsSinceDue = 0;
  return true;
}

Recorder::~Recorder() 
{

}

int 
Recorder::restart(void)
{
  return 0;
}

int
Recorder::timeSet(double newTime)
{
  return 0;
}

int 
Recorder::flush(void)
{
  return 0;
}

int
Recorder::domainChanged(void)
{
  return 0;
}

int
Recorder::removedNode(int nodeTag)
{
  return 0;
}

int
Recorder::removedElement(int eleTag)
{
  return 0;
}

int 
Recorder::setDomain(Domain &theDomain)
{
  return 0;
}

int 
Recorder::sendSelf(int commitTag, Channel &theChannel)
{
  opserr << "Recorder::sendSelf() - not yet implemented\n";
  return 0;
}

int 
Recorder::recvSelf(int commitTag, Channel &theChannel, 
		   FEM_ObjectBroker &theBroker)
{
  opserr << "Recorder::recvSelf() - not yet implemented\n";
  return 0;
}

void
Recorder::Print(OPS_Stream &s, int flag)
{
  return;
}
