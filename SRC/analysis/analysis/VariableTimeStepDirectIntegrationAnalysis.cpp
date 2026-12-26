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
// $Date: 2009-05-11 21:32:27 $
// $Source: /usr/local/cvs/OpenSees/SRC/analysis/analysis/VariableTimeStepDirectIntegrationAnalysis.cpp,v $
                                                                        
                                                                        
// File: ~/analysis/analysis/VariableTimeStepDirectIntegrationAnalysis.C
// 
// Written: fmk 
// Created: 10/00
// Revision: A
//
// Description: This file contains the implementation of the
// VariableTimeStepDirectIntegrationAnalysis class.
//
// What: "@(#) VariableTimeStepDirectIntegrationAnalysis.C, revA"

#include <VariableTimeStepDirectIntegrationAnalysis.h>
#include <EquiSolnAlgo.h>
#include <TransientIntegrator.h>
#include <Domain.h>
#include <ConvergenceTest.h>
#include <float.h>
#include <math.h>
#include <AnalysisModel.h>

// The analysis adds up its steps; the sum is a few roundings away from the
// time the steps add up to. Each addition rounds by at most half an ulp of
// its result, and the sum is at the total when within that bound (and one
// ulp of the total).
static double
roundingOfSum(double t)
{
  double a = fabs(t);
  return 0.5*(nextafter(a, HUGE_VAL) - a);
}

static bool
sumShortOfTotal(double sum, double total, double bound)
{
  double a = fabs(total);
  double tol = (bound > 0.0) ? bound + (nextafter(a, HUGE_VAL) - a) : 0.0;
  return total - sum > tol;
}

// Constructor
VariableTimeStepDirectIntegrationAnalysis::VariableTimeStepDirectIntegrationAnalysis(
			      Domain &the_Domain,
			      ConstraintHandler &theHandler,
			      DOF_Numberer &theNumberer,
			      AnalysisModel &theModel,
			      EquiSolnAlgo &theSolnAlgo,		   
			      LinearSOE &theLinSOE,
			      TransientIntegrator &theTransientIntegrator,
			      ConvergenceTest *theTest)

:DirectIntegrationAnalysis(the_Domain, theHandler, theNumberer, theModel, 
			   theSolnAlgo, theLinSOE, theTransientIntegrator, theTest)
{

}    

VariableTimeStepDirectIntegrationAnalysis::~VariableTimeStepDirectIntegrationAnalysis()
{

}    

int 
VariableTimeStepDirectIntegrationAnalysis::analyze(int numSteps, double dT, double dtMin, double dtMax, int Jd, bool flush)
{
  // get some pointers
  Domain *theDom = this->getDomainPtr();
  EquiSolnAlgo *theAlgo = this->getAlgorithm();
  TransientIntegrator *theIntegratr = this->getIntegrator();
  ConvergenceTest *theTest = theAlgo->getConvergenceTest();
  AnalysisModel *theModel = this->getModel();


  // set some variables
  int result = 0;  
  double totalTimeIncr = numSteps * dT;
  double currentTimeIncr = 0.0;
  double currentDt = dT;
  double incrBound = 0.0;   // on the rounding of the summed currentTimeIncr
  double failedDt = 0.0;    // the length of the attempt that has just failed (0 after a success)
  int failure = 0;          // and what it returned

  // loop until analysis has performed the total time incr requested: the
  // sum is at the total within its bound on rounding (a sum one ulp short,
  // as ten steps of 0.1 give, took another whole step)
  while (sumShortOfTotal(currentTimeIncr, totalTimeIncr, incrBound)) {

    // the analysis ends at the total, not past it: the last step is the
    // time left; and no step is left shorter than dtMin: when what would
    // remain after this step is shorter than dtMin, this step takes all of
    // it (in two equal steps where one would be longer than dtMax)
    double remaining = totalTimeIncr - currentTimeIncr;
    if (currentDt >= remaining)
      currentDt = remaining;
    else if (remaining - currentDt < dtMin)
      currentDt = (remaining <= dtMax) ? remaining : 0.5*remaining;

    // after a failure the next attempt must be shorter than the one that
    // failed; where the time left cannot be divided into steps of at least
    // dtMin it is not, and the analysis stops with that failure
    if (failedDt > 0.0 && !(currentDt < failedDt)) {
      opserr << "VariableTimeStepDirectIntegrationAnalysis::analyze() - ";
      opserr << " failed at time " << theDom->getCurrentTime();
      opserr << ": the step that failed (" << failedDt << ") cannot be made shorter, as the time left";
      opserr << " after it would be shorter than dtMin\n";
      return failure;
    }

    if (theModel->analysisStep(currentDt) < 0) {
      opserr << "DirectIntegrationAnalysis::analyze() - the AnalysisModel failed in newStepDomain";
      opserr << " at time " << theDom->getCurrentTime() << endln;
      theDom->revertToLastCommit();
      return -2;
    }

    if (this->checkDomainChange() != 0) {
      opserr << "VariableTimeStepDirectIntegrationAnalysis::analyze() - failed checkDomainChange\n";
      return -1;
    }

    //
    // do newStep(), solveCurrentStep() and commit() as in regular
    // DirectINtegrationAnalysis - difference is we do not return
    // if a failure - we stop the analysis & resize time step if failure
    //

    theIntegratr->setStepSize(currentDt);
    if (theIntegratr->newStep(currentDt) < 0) {
      result = -2;
    }


    if (result >= 0) {
      result = theAlgo->solveCurrentStep();
      if (result < 0) 
	result = -3;
    }    

    // AddingSensitivity:BEGIN ////////////////////////////////////
#ifdef _RELIABILITY

    TransientIntegrator* theIntegrator = this->getIntegrator();

    if (theIntegrator->shouldComputeAtEachStep()) {
	
      result = theIntegrator->computeSensitivities();
      if (result < 0) {
	opserr << "VariableTimeStepDirectIntegrationAnalysis::analyze() - the SensitivityAlgorithm failed";
	opserr << " at time ";
	opserr << theDom->getCurrentTime() << endln;
	theDom->revertToLastCommit();
	theIntegrator->revertToLastStep();
	return -5;
      }    
    }

#endif
    // AddingSensitivity:END //////////////////////////////////////

    if (result >= 0) {
      result = theIntegratr->commit();
      if (result < 0) 
	result = -4;
    }

    // if the time step was successful increment delta T for the analysis
    // otherwise revert the Domain to last committed state & see if can go on

    if (result >= 0) {
      currentTimeIncr += currentDt;
      incrBound += roundingOfSum(currentTimeIncr);
      failedDt = 0.0;
    } else {

      // invoke the revertToLastCommit
      theDom->revertToLastCommit();	    
      theIntegratr->revertToLastStep();

      // if last dT was <= min specified the analysis FAILS - return FAILURE
      if (currentDt <= dtMin) {
	opserr << "VariableTimeStepDirectIntegrationAnalysis::analyze() - ";
	opserr << " failed at time " << theDom->getCurrentTime() << endln;
	return result;
      }

      
      // if still here reset result for next loop (the next attempt must
      // be shorter than this one)
      failedDt = currentDt;
      failure = result;
      result = 0;
    }

    // now we determine a new delta T for next loop
    currentDt = this->determineDt(currentDt, dtMin, dtMax, Jd, theTest);

    // the number of iterations of a step that failed does not say how long the
    // next may be (a solver that fails at once asks for one Jd times as long):
    // it is at most half as long, but not shorter than dtMin
    if (failedDt > 0.0 && currentDt > 0.5*failedDt)
      currentDt = (0.5*failedDt > dtMin) ? 0.5*failedDt : dtMin;
  }

  if (theDom != 0 && flush) {
    theDom->flushRecorders();
  }

  return 0;
}





double 
VariableTimeStepDirectIntegrationAnalysis::determineDt(double dT, 
						       double dtMin, 
						       double dtMax, 
						       int Jd,
						       ConvergenceTest *theTest)
{
  double newDt = dT;
    
  // get the number of trial steps in the last solveCurrentStep()
  double numLastIter = 1.0;
  if (theTest != 0)
    numLastIter = theTest->getNumTests();
  
  
  // determine new dT based on last dT and Jd and #iter of last step
  double factor = Jd/numLastIter;
  newDt *= factor;
  
  // ensure: dtMin <~~ dT <= dtMax
  // (dtMin itself, not dtMin - DBL_EPSILON: a failure at dtMin already ends
  // the analysis, and steps a hair short of dtMin add up short of the total)
  if (newDt < dtMin)
    newDt = dtMin;
  else if (newDt > dtMax)
    newDt = dtMax;
    
  return newDt;
}


