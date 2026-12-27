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

// $Revision: 1.13 $
// $Date: 2010-06-01 23:47:54 $
// $Source: /usr/local/cvs/OpenSees/SRC/analysis/integrator/DisplacementControl.cpp,v $


// File: ~/analysis/integrator/DisplacementControl.C
// 
// Written: fmk 
// Created: 07/98
// Revision: A
//
// Description: This file contains the class definition for DisplacementControl.
// DisplacementControl is an algorithmic class for performing a static analysis
// using the arc length scheme, that is within a load step the following
// constraint is enforced: dU^TdU + alpha^2*dLambda^2 = DisplacementControl^2
// where dU is change in nodal displacements for step, dLambda is
// change in applied load and DisplacementControl is a control parameter.
//
// What: "@(#) DisplacementControl.C, revA"


#include <DisplacementControl.h>
#include <AnalysisModel.h>
#include <LinearSOE.h>
#include <Vector.h>
#include <Channel.h>
#include <math.h>
#include <Domain.h>
#include <Node.h>
#include <DOF_Group.h>
#include <DOF_GrpIter.h>
#include <ID.h>
#include <stdlib.h>
#include <FE_Element.h>
#include <FE_EleIter.h>
#include <LoadPattern.h>
#include <LoadPatternIter.h>
#include <Parameter.h>
#include <ParameterIter.h>
#include <EquiSolnAlgo.h>
#include <Matrix.h>
#include <TaggedObjectStorage.h>
#include <elementAPI.h>

void* OPS_DisplacementControlIntegrator()
{
    if(OPS_GetNumRemainingInputArgs() < 3) {
       opserr<<"insufficient arguments for DisplacementControl\n";
       return 0;
    }

    // node, dof
    int iData[2];
    int numData = 2;
    if(OPS_GetIntInput(&numData,&iData[0]) < 0) {
	opserr << "WARNING failed to read node tag and ndf\n";
	return 0;
    }

    double incr;
    numData = 1;
    if(OPS_GetDoubleInput(&numData,&incr) < 0) {
	opserr << "WARNING failed to read incr\n";
	return 0;
    }

    // numIter,dumin,dumax
    int numIter = 1;
    int formTangent = 0;
    double data[2] = {incr,incr};
    if(OPS_GetNumRemainingInputArgs() > 2) {
       numData = 1;
       if(OPS_GetIntInput(&numData,&numIter) < 0) {
	   opserr << "WARNING failed to read numIter\n";
	   return 0;
       }
       numData = 2;
       if(OPS_GetDoubleInput(&numData,&data[0]) < 0) {
	   opserr << "WARNING failed to read dumin and dumax\n";
	   return 0;
       }
    }

    if (OPS_GetNumRemainingInputArgs() == 1) {
      	std::string type = OPS_GetString();
	if(type=="-initial" || type=="-Initial") {
	    formTangent = 1;
	} 
    }

    // check node
    Domain* theDomain = OPS_GetDomain();
    Node *theNode = theDomain->getNode(iData[0]);
    if(theNode == 0) {
       opserr << "WARNING integrator DisplacementControl node dof dU : Node does not exist\n";
       return 0;
    }

    int numDOF = theNode->getNumberDOF();
    if(iData[1] <= 0 || iData[1] > numDOF) {
       opserr << "WARNING integrator DisplacementControl node dof dU : invalid dof given\n";
       return 0;
    }

    return new DisplacementControl(iData[0],iData[1]-1,
				   incr,theDomain,
				   numIter,data[0],data[1], 
				   formTangent);
}


DisplacementControl::DisplacementControl(int node, int dof, 
					 double increment, 
					 Domain *domain,
					 int numIncr,
					 double min, double max, int tang) 
:StaticIntegrator(INTEGRATOR_TAGS_DisplacementControl),
   theNode(node), theDof(dof), theIncrement(increment), startIncrement(increment), theDomain(domain),
   deltaUhat(0), deltaUbar(0), deltaU(0), phat(0), deltaUstep(0),
   deltaLambdaStep(0.0), currentLambda(0.0),
   specNumIncrStep(numIncr), numIncrLastStep(numIncr),
   minIncrement(min), maxIncrement(max)
{
  tangFlag = tang;

   // to avoid divide-by-zero error on first update() ensure numIncr != 0
   if (numIncr == 0) {
      opserr << "WARNING DisplacementControl::DisplacementControl() -";
      opserr << " numIncr set to 0, 1 assumed\n";
      specNumIncrStep = 1;
      numIncrLastStep = 1;
           
   }

}

DisplacementControl::~DisplacementControl()
{
    // delete any vector object created
   if (deltaUhat != 0)
      delete deltaUhat;
   if (deltaU != 0)
     delete deltaU;
   if (deltaUstep != 0)
     delete deltaUstep;
   if (deltaUbar != 0)
     delete deltaUbar;
   if (phat != 0)
     delete phat;
}
 
   int
DisplacementControl::newStep(void)
{

   // get pointers to AnalysisModel and LinearSOE
   AnalysisModel *theModel = this->getAnalysisModel();
   LinearSOE *theLinSOE = this->getLinearSOE();
   if (theModel == 0 || theLinSOE == 0) {
      opserr << "WARNING DisplacementControl::newStep() ";
      opserr << "No AnalysisModel or LinearSOE has been set\n";
      return -1;
   }

   this->startSensitivityStep();

   // at every step: the factors of a constraint may change with the time
   if (this->findTerms(theModel->getDomainPtr()) < 0)
      return -1;

   if (theTerms.empty()) {
      opserr << "DisplacementControl::newStep() - dof " << theDof+1 << " of node " << theNode << " is fixed\n";
      return -1;
   }

   if (theDomain == 0)
     theDomain = theModel->getDomainPtr();   
     
   // determine increment for this iteration
   double factor = double(specNumIncrStep)/numIncrLastStep;
   theIncrement *=factor;

   if (theIncrement < minIncrement)
      theIncrement = minIncrement;
   else if (theIncrement > maxIncrement)
      theIncrement = maxIncrement;


   // get the current load factor
   currentLambda = theModel->getCurrentDomainTime();

   // determine dUhat
   if (this->formTangent(tangFlag) < 0) {
      opserr << "DisplacementControl::newStep(void) - failed to form the tangent\n";
      return -1;
   }
   theLinSOE->setB(*phat);
   if (theLinSOE->solve() < 0) {
      opserr << "DisplacementControl::newStep(void) - failed in solver\n";
      return -1;
   }

   (*deltaUhat) = theLinSOE->getX();
   Vector &dUhat = *deltaUhat;// this is the Uft in the nonlinear lecture notes
   double dUahat = sumTerms(theTerms, dUhat);// this is the component of the Uft in our nonlinear lecture notes

   if (dUahat == 0.0) {
      opserr << "WARNING DisplacementControl::newStep() ";
      opserr << "dUahat is zero -- zero reference displacement at control node DOF\n";
      return -1;
   }

   // determine delta lambda(1) == dlambda    
   double dlambda = theIncrement/dUahat; // this is the dlambda of the 1st step

  // calldLambda1dh=theIncrement;
   deltaLambdaStep = dlambda;
   currentLambda += dlambda;

   // determine delta U(1) == dU
   (*deltaU) = dUhat;
   (*deltaU) *= dlambda;// this is eq(4) in the paper {dU}_1=dLAmbda1*Uft.
   (*deltaUstep) = (*deltaU);


   // update model with delta lambda and delta U
   theModel->incrDisp(*deltaU); 
   if (theModel->applyLoadDomain(currentLambda) < 0)
      return -1;
   if (theModel->updateDomain() < 0) {
      opserr << "DisplacementControl::newStep - model failed to update for new dU\n";
      return -1;
   }

   numIncrLastStep = 0;
   return 0;
}

int DisplacementControl::update(const Vector &dU)
{
 //  opserr<<"Update: Start"<<endln;

   if (theTerms.empty()) {
      opserr << "DisplacementControl::update() - newStep has not been called\n";
      return -1;
   } 
   AnalysisModel *theModel = this->getAnalysisModel();
   LinearSOE *theLinSOE = this->getLinearSOE();    
   if (theModel == 0 || theLinSOE == 0) {
      opserr << "WARNING DisplacementControl::update() ";
      opserr << "No AnalysisModel or LinearSOE has been set\n";

      return -1;
   }

   (*deltaUbar) = dU; // have to do this as the SOE is gonna change
   double dUabar = sumTerms(theTerms, *deltaUbar);//dUbar is the vector of residual displacement and dUabar is its component
    // opserr<<" DisplacementControl:: deltaUbar = "<<*deltaUbar<<endln; 

   // determine dUhat    
   theLinSOE->setB(*phat);
   if (theLinSOE->solve() < 0) {
      opserr << "DisplacementControl::update(void) - failed in solver\n";
      return -1;
   }
   (*deltaUhat) = theLinSOE->getX();    

   double dUahat = sumTerms(theTerms, *deltaUhat);
   if (dUahat == 0.0) {
      opserr << "WARNING DisplacementControl::update() ";
      opserr << "dUahat is zero -- zero reference displacement at control node DOF\n";
      return -1;
   }

   // determine delta lambda(1) == dlambda    
   double dLambda = -dUabar/dUahat;// this dLambda i,j

   // determine delta U(i)
   (*deltaU) = (*deltaUbar);   
   deltaU->addVector(1.0, *deltaUhat,dLambda);


   // update dU and dlambda
   (*deltaUstep) += *deltaU;
   deltaLambdaStep += dLambda;
   currentLambda += dLambda;

   // update the model
   theModel->incrDisp(*deltaU);    
   if (theModel->applyLoadDomain(currentLambda) < 0)
      return -1;
   if (theModel->updateDomain() < 0) {
      opserr << "DisplacementControl::update - model failed to update for new dU\n";
      return -1;
   }

   // set the X soln in linearSOE to be deltaU for convergence Test
   theLinSOE->setX(*deltaU);

   numIncrLastStep++;

   return 0;
}



int 
DisplacementControl::domainChanged(void)
{
   // we first create the Vectors needed
  //opserr<<" this is the domain change function"<<endln;//Abbas
   AnalysisModel *theModel = this->getAnalysisModel();
   LinearSOE *theLinSOE = this->getLinearSOE(); 
    if (theModel == 0 || theLinSOE == 0) {
      opserr << "WARNING DisplacementControl::update() ";
      opserr << "No AnalysisModel or LinearSOE has been set\n";
      return -1;
   }    
   int size = theModel->getNumEqn(); // ask model in case N+1 space

   if (deltaUhat == 0 || deltaUhat->Size() != size) { // create new Vector
      if (deltaUhat != 0)
	 delete deltaUhat;   // delete the old
      deltaUhat = new Vector(size);
      if (deltaUhat == 0 || deltaUhat->Size() != size) { // check got it
	 opserr << "FATAL DisplacementControl::domainChanged() - ran out of memory for";
	 opserr << " deltaUhat Vector of size " << size << endln;
	 exit(-1);
      }
   }
  

   if (deltaUbar == 0 || deltaUbar->Size() != size) { // create new Vector
      if (deltaUbar != 0)
	 delete deltaUbar;   // delete the old
      deltaUbar = new Vector(size);
      if (deltaUbar == 0 || deltaUbar->Size() != size) { // check got it
	opserr << "FATAL DisplacementControl::domainChanged() - ran out of memory for";
	opserr << " deltaUbar Vector of size " << size << endln;
	exit(-1);
      }
   }

   if (deltaU == 0 || deltaU->Size() != size) { // create new Vector
     if (deltaU != 0)
       delete deltaU;   // delete the old
     deltaU = new Vector(size);
     if (deltaU == 0 || deltaU->Size() != size) { // check got it
       opserr << "FATAL DisplacementControl::domainChanged() - ran out of memory for";
       opserr << " deltaU Vector of size " << size << endln;
       exit(-1);
      }
   }

   if (deltaUstep == 0 || deltaUstep->Size() != size) { 
      if (deltaUstep != 0)
	delete deltaUstep;  
      deltaUstep = new Vector(size);
      if (deltaUstep == 0 || deltaUstep->Size() != size) { 
	 opserr << "FATAL DisplacementControl::domainChanged() - ran out of memory for";
	 opserr << " deltaUstep Vector of size " << size << endln;
	 exit(-1);
      }
   }

   if (phat == 0 || phat->Size() != size) { 
      if (phat != 0)
	 delete phat;  
      phat = new Vector(size);
      if (phat == 0 || phat->Size() != size) { 
	 opserr << "FATAL DisplacementControl::domainChanged() - ran out of memory for";
	 opserr << " phat Vector of size " << size << endln;
	 exit(-1);
      }
   }    


   this->forgetSensitivities(); // the equations may have another order
   Domain *theDomain=theModel->getDomainPtr();

   // now we have to determine phat
   // do this by incrementing lambda by 1, applying load
   // and getting phat from unbalance.
   currentLambda = theModel->getCurrentDomainTime();
   currentLambda += 1.0;
   int loadResult = theModel->applyLoadDomain(currentLambda);
   if (this->formUnbalance() < 0) // NOTE: this assumes unbalance at last was 0
      loadResult = -1;
   (*phat) = theLinSOE->getB();

   currentLambda -= 1.0;
   theModel->setCurrentDomainTime(currentLambda);
   if (loadResult < 0)
      return -1;


   // check there is a reference load
   int haveLoad = 0;
   for (int i=0; i<size; i++)
      if ( (*phat)(i) != 0.0 ) {
	 haveLoad = 1;
	 i = size;
      }

   if (haveLoad == 0) {
      opserr << "WARNING DisplacementControl::domainChanged() - zero reference load";
      return -1;
   }

   // lastly we determine the equations of the nodal dof
   return this->findTerms(theDomain);
}

int
DisplacementControl::findTerms(Domain *domain)
{
   theTerms.clear();

   Node *theNodePtr = (domain != 0) ? domain->getNode(theNode) : 0;
   if (theNodePtr == 0) {
      opserr << "DisplacementControl - no node " << theNode << endln;
      return -1;
   }

   if (theDof < 0 || theDof >= theNodePtr->getNumberDOF()) {
      opserr << "DisplacementControl - node " << theNode << " has no dof " << theDof+1 << endln;
      return -1;
   }

   DOF_Group *theGroup = theNodePtr->getDOF_GroupPtr();
   if (theGroup != 0)
      theTerms = getTerms(*theGroup, theDof);

   return 0;
}

int
DisplacementControl::revertToStart(void)
{
  // the first step is as long as it was given
  theIncrement = startIncrement;
  numIncrLastStep = specNumIncrStep;
  deltaLambdaStep = 0.0;
  return 0;
}

int
DisplacementControl::sendSelf(int cTag,
      Channel &theChannel)
{
  Vector data(11);
  data(10) = startIncrement;
  data(0) = theNode;
  data(1) = theDof;
  data(2) = theIncrement;
  data(3) = 0.0; // free: the equations are found anew
  data(4) = deltaLambdaStep;
  data(5) = currentLambda;
  data(6) = specNumIncrStep;
  data(7) = numIncrLastStep;
  data(8) = minIncrement;
  data(9) = maxIncrement;

  if (theChannel.sendVector(this->getDbTag(), cTag, data) < 0) {
    opserr << "DisplacementControl::sendSelf() - failed to send the Vector\n";
    return -1;
  }
  
  return 0;  
}


int
DisplacementControl::recvSelf(int cTag,
      Channel &theChannel, FEM_ObjectBroker &theBroker)
{
  Vector data(11);
  if (theChannel.recvVector(this->getDbTag(), cTag, data) < 0) {
    opserr << "DisplacementControl::sendSelf() - failed to send the Vector\n";
    return -1;
  }

  theNode = (int)data(0);
  theDof = (int)data(1);
  theIncrement = data(2);
  deltaLambdaStep = data(4);
  currentLambda = data(5);
  specNumIncrStep = (int)data(6);
  numIncrLastStep = (int)data(7);
  minIncrement = data(8);
  maxIncrement = data(9);
  startIncrement = data(10);
  
  return 0;
}

void
DisplacementControl::Print(OPS_Stream &s, int flag)
{
   // TO FINISH    
}

int
DisplacementControl::computeSensitivities(void)
{
  if (phat == 0)
    return -1;

  return this->computePathSensitivities(*phat);
}

int
DisplacementControl::getLoadFactorSensitivity(const Vector &v, const Vector &uhat,
					      const Vector &startU, double startLambda,
					      double &dLambda)
{
  // the increment of the dof is prescribed: it does not depend on the parameter
  double dUahat = sumTerms(theTerms, uhat);
  if (dUahat == 0.0) {
    opserr << "WARNING DisplacementControl::getLoadFactorSensitivity() - dUahat is zero\n";
    return -1;
  }

  dLambda = (sumTerms(theTerms, startU) - sumTerms(theTerms, v))/dUahat;
  return 0;
}
