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
// $Date: 2003-03-04 00:48:12 $
// $Source: /usr/local/cvs/OpenSees/SRC/domain/pattern/TimeSeriesIntegrator.h,v $
                                                                        
// Written: MHS
// Created: 10/99
// Revision: A
//
// Description: This file contains the class definition for TimeSeriesIntegrator.
// TimeSeriesIntegrator is an abstract base class, i.e. no objects of it's
// type can be created. A TimeSeriesIntegrator describes the numerical integration
// of a ground motion record used in a dynamic analysis.
//
// What: "@(#) TimeSeries.h, revA"

#ifndef TimeSeriesIntegrator_h
#define TimeSeriesIntegrator_h

#include <MovableObject.h>
#include <TimeSeries.h>

class TimeSeries;

class TimeSeriesIntegrator : public MovableObject
{
  public:
    TimeSeriesIntegrator(int classTag);

    virtual ~TimeSeriesIntegrator();

    virtual TimeSeries* integrate(TimeSeries *theSeries, double delta) = 0;

    virtual TimeSeries* differentiate(TimeSeries *theSeries, double delta) = 0;

  protected:
    // The number of samples of an integration or differentiation: at the
    // summed times start, start + delta, ... up to the series' last point
    // (getStartTime() + getDuration()), the last one decided within the
    // bound on the rounding of that sum (as the domain does for the
    // analysis time). The loops sum their time the same way and read the
    // series with getFactorAt(time, bound).
    // A series whose samples a Vector cannot hold (an end very far away, a
    // tiny delta) is refused before counting: 0 samples, with a message.
    static long long numberOfSamples(TimeSeries *theSeries, double delta) {
      double t = theSeries->getStartTime();
      double end = t + theSeries->getDuration();
      double estimate = (end - t)/delta + 2.0;
      if (!(estimate < 2147483647.0)) {
	opserr << "WARNING TimeSeriesIntegrator - the series from " << t << " to " << end
	       << " in steps of " << delta << " has more samples than a Vector can hold;"
	       << " it is not integrated\n";
	return 0;
      }
      double bound = 0.0;
      long long n = 0;
      while (!TimeSeries::isAfter(t, end, bound)) {
	n++;
	double next = t + delta;
	if (next == t)
	  break;
	bound += TimeSeries::roundingOfSum(next);
	t = next;
      }
      return n;
    }

  private:
};

#endif

