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
// $Date: 2008-09-16 18:17:45 $
// $Source: /usr/local/cvs/OpenSees/SRC/analysis/algorithm/equiSolnAlgo/EquiSolnAlgo.cpp,v $
                                                                        
                                                                        
// File: ~/OOP/analysis/algorithm/EquiSolnAlgo.C 
// 
// Written: fmk 
// Created: 11/96 
// Revision: A 
//

// Description: This file contains the class implementation for 
// EquiSolnAlgo. EquiSolnAlgo is an abstract base class, 
// i.e. no objects of it's type can be created.  Its subclasses deifine
// the sequence of operations to be performed in the analysis by static
// equilibrium of a finite element model.  
// 
// What: "@(#)EquiSolnAlgo.C, revA"


#include <EquiSolnAlgo.h>
#include <AnalysisModel.h>
#include <IncrementalIntegrator.h>
#include <LinearSOE.h>
#include <ConvergenceTest.h>
#include <Domain.h>

EquiSolnAlgo::EquiSolnAlgo(int clasTag)
:SolutionAlgorithm(clasTag),
 theModel(0), theIntegrator(0), theSysOfEqn(0), theTest(0),
 factoredRevision(-1), factoredDataStamp(-1)
{

}

// A kept factorization belongs to the integrator's coefficients (its tangent revision) and
// to the data entering the system matrices (the domain's matrix-data stamp); a change to the
// model's structure resets it through domainChanged(), and a new integrator or system of
// equations through setLinks().
static long long
matrixDataStampOf(AnalysisModel *theModel)
{
  Domain *theDomain = (theModel != 0) ? theModel->getDomainPtr() : 0;
  return (theDomain != 0) ? theDomain->getMatrixDataStamp() : 0;
}

void
EquiSolnAlgo::factorizationFormed(void)
{
  if (theIntegrator != 0)
    factoredRevision = theIntegrator->getTangentRevision();
  factoredDataStamp = matrixDataStampOf(theModel);
}

void
EquiSolnAlgo::factorizationLost(void)
{
  // the sentinel setLinks() uses: no factorization is current
  factoredRevision = -1;
  factoredDataStamp = -1;
}

bool
EquiSolnAlgo::factorizationIsStale(void) const
{
  if (theIntegrator == 0)
    return false;
  return theIntegrator->getTangentRevision() != factoredRevision
    || matrixDataStampOf(theModel) != factoredDataStamp;
}

EquiSolnAlgo::~EquiSolnAlgo()
{

}

void 
EquiSolnAlgo::setLinks(AnalysisModel &theNewModel, 
		       IncrementalIntegrator &theNewIntegrator,
		       LinearSOE &theSOE,
		       ConvergenceTest *theConvergenceTest)
{
    theModel = &theNewModel;
    theIntegrator = &theNewIntegrator;
    theSysOfEqn = &theSOE;
    theTest = theConvergenceTest;

    // a new integrator or system of equations: nothing factored before belongs to them
    // (a new integrator's tangent revision starts again, so it could otherwise match)
    factoredRevision = -1;
    factoredDataStamp = -1;

    this->setConvergenceTest(theConvergenceTest);
}


int 
EquiSolnAlgo::setConvergenceTest(ConvergenceTest *theConvergenceTest)
{
  theTest = theConvergenceTest;
  return 0;
}

ConvergenceTest *
EquiSolnAlgo::getConvergenceTest(void)
{
  return theTest;
}




AnalysisModel *
EquiSolnAlgo::getAnalysisModelPtr(void) const
{
    return theModel;
}



IncrementalIntegrator *
EquiSolnAlgo::getIncrementalIntegratorPtr(void) const
{
    return theIntegrator;
}



LinearSOE *
EquiSolnAlgo::getLinearSOEptr(void) const
{
    return theSysOfEqn;
}
    

