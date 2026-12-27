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
                                                                        
// $Revision: 1.5 $
// $Date: 2010-02-16 18:57:05 $
// $Source: /usr/local/cvs/OpenSees/SRC/domain/pattern/TimeSeries.cpp,v $
                                                                        
                                                                        
// Written: fmk 
// Created: 07/99
// Revision: A
//
// Purpose: This file contains the class definition for TimeSeries.
// TimeSeries is an abstract class. A TimeSeries object is used to
// determine the load factor to be applied to the loads in a pettern.
// to the model. 
//
// What: "@(#) TimeSeries.C, revA"

#include <TimeSeries.h>
#include <math.h>
#include <TaggedObject.h>
#include <MapOfTaggedObjects.h>

static MapOfTaggedObjects theTimeSeriesObjects;

bool OPS_addTimeSeries(TimeSeries *newComponent) {
  return theTimeSeriesObjects.addComponent(newComponent);
}

bool OPS_removeTimeSeries(int tag) {
    TaggedObject* obj = theTimeSeriesObjects.removeComponent(tag);
    if (obj != 0) {
	delete obj;
	return true;
    }
    return false;
}

TimeSeries *OPS_getTimeSeries(int tag) {

  TaggedObject *theResult = theTimeSeriesObjects.getComponentPtr(tag);
  if (theResult == 0) {
    opserr << "TimeSeries *getTimeSeries(int tag) - none found with tag: " << tag << endln;
    return 0;
  }
  TimeSeries *theSeries = (TimeSeries *)theResult;

  return theSeries->getCopy();
}

void OPS_clearAllTimeSeries(void) {
  theTimeSeriesObjects.clearAll();
}
    

TimeSeries::TimeSeries(int tag, int classTag)
  :TaggedObject(tag), MovableObject(classTag)
{

}

TimeSeries::TimeSeries(int classTag)
  :TaggedObject(0), MovableObject(classTag)
{

}

TimeSeries::~TimeSeries()
{

}

// the tolerance for comparing a time with a limit: the bound on the time's
// rounding and one ulp of the limit; none when the time is exact
static double
timeLimitTolerance(double limit, double timeTolerance)
{
  if (timeTolerance <= 0.0)
    return 0.0;
  double a = fabs(limit);
  return timeTolerance + (nextafter(a, HUGE_VAL) - a);
}

bool
TimeSeries::isAfter(double pseudoTime, double limit, double timeTolerance)
{
  // pseudoTime - limit is exact when the two are close (Sterbenz)
  return pseudoTime - limit > timeLimitTolerance(limit, timeTolerance);
}

bool
TimeSeries::isBefore(double pseudoTime, double limit, double timeTolerance)
{
  return limit - pseudoTime > timeLimitTolerance(limit, timeTolerance);
}

double
TimeSeries::roundingOfSum(double t)
{
  double a = fabs(t);
  return 0.5*(nextafter(a, HUGE_VAL) - a);
}
