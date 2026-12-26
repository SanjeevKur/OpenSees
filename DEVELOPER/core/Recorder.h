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
                                                                        
// $Revision: 1.7 $
// $Date: 2010-04-23 22:47:42 $
// $Source: /usr/local/cvs/OpenSees/SRC/recorder/Recorder.h,v $
                                                                        
                                                                        
#ifndef Recorder_h
#define Recorder_h

// Written: fmk 
// Created: 11/98
// Revision: A
//
// Description: This file contains the class definition for Recorder.
// Recorder is an abstract base class. An Recorder object is used
// in the program to store/restore information at each commit().
//
// What: "@(#) Recorder.h, revA"

class Domain;
#include <MovableObject.h>
#include <TaggedObject.h>


class Recorder: public MovableObject, public TaggedObject
{
  public:
    Recorder(int classTag);
    virtual ~Recorder();

    virtual int record(int commitTag, double timeStamp) =0;
    virtual int flush();

    virtual int restart(void);
    // the domain's clock was set to newTime (loadConst -time, setTime,
    // reset): a recorder that records every deltaT starts its interval
    // again at newTime instead of waiting for the time it was last due
    virtual int timeSet(double newTime);
    virtual int domainChanged(void);

    // called by the Domain when it removes a node or an element (still alive
    // during the call): a recorder that keeps pointers to it, or to its
    // responses, drops them and writes NaN for it from then on
    virtual int removedNode(int nodeTag);
    virtual int removedElement(int eleTag);
    virtual int setDomain(Domain &theDomain);
    virtual int sendSelf(int commitTag, Channel &theChannel);  
    virtual int recvSelf(int commitTag, Channel &theChannel, 
			 FEM_ObjectBroker &theBroker);

    virtual void Print(OPS_Stream &s, int flag); 
	virtual double getRecordedValue(int clmnId, int rowOffset, bool reset) { return 0; } //added by SAJalali

  protected:
    // whether a recorder that records every deltaT is due at timeStamp; if so
    // the next time is set one deltaT on (always due where deltaT is 0). Due is
    // within relDeltaTTol*deltaT, and within the rounding that the domain's time,
    // a sum of steps, can have gathered since the next time was set
    bool isDue(double timeStamp, double deltaT, double relDeltaTTol,
	       double &nextTimeStampToRecord, const Domain *theDomain);

  private:
    static int lastRecorderTag;
    double boundWhenSet; // the bound on the time's rounding when the next time was set
};


#endif

