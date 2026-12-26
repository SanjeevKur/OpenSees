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
                                                                        
// $Revision: 1.8 $
// $Date: 2007-04-02 23:42:26 $
// $Source: /usr/local/cvs/OpenSees/SRC/analysis/integrator/TransientIntegrator.cpp,v $
                                                                        
                                                                        
// File: ~/analysis/integrator/TransientIntegrator.C
// 
// Written: fmk 
// Created: Tue Sept 17 15:54:47: 1996
// Revision: A
//
// Description: This file contains the class definition for TransientIntegrator.
// TransientIntegrator is an algorithmic class for setting up the finite element
// equations for a static analysis and for Incrementing the nodal displacements
// with the values in the soln vector to the LinearSOE object. 
//
// What: "@(#) TransientIntegrator.C, revA"

#include <TransientIntegrator.h>
#include <FE_Element.h>
#include <LinearSOE.h>
#include <AnalysisModel.h>
#include <Vector.h>
#include <Matrix.h>
#include <ID.h>
#include <math.h>
#include <DOF_Group.h>
#include <FE_EleIter.h>
#include <DOF_GrpIter.h>

TransientIntegrator::TransientIntegrator(int clasTag)
:IncrementalIntegrator(clasTag)
{

}

TransientIntegrator::~TransientIntegrator()
{

}

int 
TransientIntegrator::formTangent(int statFlag, double iFact, double cFact)
{
  iFactor = iFact;
  cFactor = cFact;
  return this->formTangent(statFlag);
}

int 
TransientIntegrator::formTangent(int statFlag)
{
    int result = 0;
    statusFlag = statFlag;

    LinearSOE *theLinSOE = this->getLinearSOE();
    AnalysisModel *theModel = this->getAnalysisModel();
    if (theLinSOE == 0 || theModel == 0) {
	opserr << "WARNING TransientIntegrator::formTangent() ";
	opserr << "no LinearSOE or AnalysisModel has been set\n";
	return -1;
    }
    
    // the loops to form and add the tangents are broken into two for 
    // efficiency when performing parallel computations
    
    theLinSOE->zeroA();

    // do modal damping
    bool inclModalMatrix=theModel->inclModalDampingMatrix();
    if (inclModalMatrix == true) {
      const Vector *modalValues = theModel->getModalDampingFactors();
      if (modalValues != 0) {
	this->addModalDampingMatrix(modalValues);
      }
    }


    // loop through the DOF_Groups and add the unbalance
    DOF_GrpIter &theDOFs = theModel->getDOFs();
    DOF_Group *dofPtr;
    
    while ((dofPtr = theDOFs()) != 0) {
	if (theLinSOE->addA(dofPtr->getTangent(this),dofPtr->getID()) <0) {
	    opserr << "TransientIntegrator::formTangent() - failed to addA:dof\n";
	    result = -1;
	}
    }    

    // loop through the FE_Elements getting them to add the tangent    
    FE_EleIter &theEles2 = theModel->getFEs();    
    FE_Element *elePtr;    
    while((elePtr = theEles2()) != 0)     {
	if (theLinSOE->addA(elePtr->getTangent(this),elePtr->getID()) < 0) {
	    opserr << "TransientIntegrator::formTangent() - failed to addA:ele\n";
	    result = -2;
	}
    }
    return result;
}


    
int
TransientIntegrator::formUnbalance(void) {
    LinearSOE *theLinSOE = this->getLinearSOE();
    AnalysisModel *theModel = this->getAnalysisModel();

    if (theModel == 0 || theLinSOE == 0) {
 	opserr << "WARNING IncrementalIntegrator::formUnbalance -";
	opserr << " no AnalysisModel or LinearSOE has been set\n";
	return -1;
    }
    
    theLinSOE->zeroB();

    // do modal damping
    const Vector *modalValues = theModel->getModalDampingFactors();
    if (modalValues != 0) {
      this->addModalDampingForce(modalValues);
    }

    if (this->formElementResidual() < 0) {
	opserr << "WARNING IncrementalIntegrator::formUnbalance ";
	opserr << " - this->formElementResidual failed\n";
	return -1;
    }

    if (this->formNodalUnbalance() < 0) {
	opserr << "WARNING IncrementalIntegrator::formUnbalance ";
	opserr << " - this->formNodalUnbalance failed\n";
	return -2;
    }    

    return 0;
}
    
// The _TP kinds weight the forces at both ends of a step, and keep those at its
// end for the next step. The constraints of the penalty and Lagrange handlers
// have no part in this: they must hold at the end of each step, and what is kept
// of one that did not hold would come back with the opposite sign step after step.
int
TransientIntegrator::formUnbalanceToKeep(double modalFactor)
{
    LinearSOE *theLinSOE = this->getLinearSOE();
    AnalysisModel *theModel = this->getAnalysisModel();

    if (theModel == 0 || theLinSOE == 0) {
	opserr << "WARNING TransientIntegrator::formUnbalanceToKeep -";
	opserr << " no AnalysisModel or LinearSOE has been set\n";
	return -1;
    }

    theLinSOE->zeroB();

    const Vector *modalValues = theModel->getModalDampingFactors();
    if (modalValues != 0 && this->addModalDampingForce(modalValues, modalFactor) < 0)
	return -1;

    if (this->formElementResidual() < 0 || this->formNodalUnbalance() < 0)
	return -2;

    FE_Element *elePtr;
    FE_EleIter &theEles = theModel->getFEs();
    while ((elePtr = theEles()) != 0) {
	if (elePtr->getElement() == 0 &&
	    theLinSOE->addB(elePtr->getResidual(this), elePtr->getID(), -1.0) < 0)
	    return -3;
    }

    return 0;
}

// A system of equations has room for the entries of the model's graph, and most
// kinds leave out others without a word. A matrix that is full by the method is
// therefore checked: the system solves for a known vector, and every equation of
// the matrix given must be fulfilled. The factors are those the step needs anyway.
int
TransientIntegrator::setWholeTangent(const Matrix &A)
{
    LinearSOE *theLinSOE = this->getLinearSOE();
    if (theLinSOE == 0)
	return -1;

    int size = theLinSOE->getNumEqn();
    if (size == 0)
	return 0;

    ID id(size);
    for (int i=1; i<size; i++)
	id(i) = id(i-1) + 1;

    theLinSOE->zeroA();
    if (theLinSOE->addA(A, id) < 0)
	return -2;

    // a vector without a pattern, in the units of each unknown
    Vector x(size);
    for (int i=0; i<size; i++) {
	double part = 0.6180339887498949*(i+1);
	double diagonal = fabs(A(i,i));
	x(i) = (1.0 + part - floor(part))/(diagonal > 0.0 ? sqrt(diagonal) : 1.0);
    }

    Vector b(size);
    b.addMatrixVector(0.0, A, x, 1.0);
    theLinSOE->setB(b);
    if (theLinSOE->solve() < 0)
	return -3;

    const Vector &solved = theLinSOE->getX();
    for (int i=0; i<size; i++) {
	double off = -b(i);
	double terms = fabs(b(i));
	for (int j=0; j<size; j++) {
	    double term = A(i,j)*solved(j);
	    off += term;
	    terms += fabs(term);
	}
	if (!(fabs(off) <= 1.0e-8*terms)) {
	    opserr << "WARNING the integrator needs a full matrix and the system of equations";
	    opserr << " has no place for all of it; use system FullGeneral\n";
	    return -4;
	}
    }

    return 0;
}

int
TransientIntegrator::formEleResidual(FE_Element *theEle)
{
  theEle->zeroResidual();
  theEle->addRIncInertiaToResidual();
  return 0;
}    

int
TransientIntegrator::formNodUnbalance(DOF_Group *theDof)
{
  theDof->zeroUnbalance();
  theDof->addPIncInertiaToUnbalance();
  return 0;
}    



