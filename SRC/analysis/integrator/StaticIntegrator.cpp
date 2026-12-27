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
// $Date: 2003-02-14 23:00:49 $
// $Source: /usr/local/cvs/OpenSees/SRC/analysis/integrator/StaticIntegrator.cpp,v $
                                                                        
                                                                        
// File: ~/analysis/integrator/StaticIntegrator.C
// 
// Written: fmk 
// Created: 11/96
// Revision: A
//
// Description: This file contains the class definition for StaticIntegrator.
// StaticIntegrator is an algorithmic class for setting up the finite element
// equations for a static analysis and for Incrementing the nodal displacements
// with the values in the soln vector to the LinearSOE object. 
//
// What: "@(#) StaticIntegrator.C, revA"

#include <StaticIntegrator.h>
#include <FE_Element.h>
#include <LinearSOE.h>
#include <AnalysisModel.h>
#include <Vector.h>
#include <DOF_Group.h>
#include <Channel.h>
#include <FEM_ObjectBroker.h>

#include <Domain.h>
#include <Node.h>
#include <NodeIter.h>
#include <FE_Element.h>
#include <FE_EleIter.h>
#include <DOF_Group.h>
#include <DOF_GrpIter.h>
#include <LoadPattern.h>
#include <LoadPatternIter.h>
#include <NodalLoad.h>
#include <NodalLoadIter.h>
#include <Parameter.h>
#include <ParameterIter.h>

StaticIntegrator::StaticIntegrator(int clasTag)
 :IncrementalIntegrator(clasTag), lastPathStep(0), loadDirection(0),
  stepCommitted(false), commitTime(0.0), missedSensitivities(false), sensitivityOf(-1)
{

    // for subclasses
}

StaticIntegrator::~StaticIntegrator()
{
  delete lastPathStep;
}

int
StaticIntegrator::commit(void)
{
  AnalysisModel *theModel = this->getAnalysisModel();
  Domain *theDomain = (theModel != 0) ? theModel->getDomainPtr() : 0;
  if (theDomain == 0)
    return this->IncrementalIntegrator::commit();

  double dTime = theDomain->getCurrentTime() - theDomain->getCommittedTime();
  if (dTime != 0.0) {
    int node = 0, dof = -1;
    if (!this->getPrescribedDOF(node, dof)) {
      node = 0;
      dof = -1;
    }
    theDomain->keepStaticStep(this->followsPath(), node, dof);
  }

  int result = this->IncrementalIntegrator::commit();
  if (result < 0)
    theDomain->forgetStaticStep();
  else {
    stepCommitted = true;
    commitTime = theDomain->getCurrentTime();
    if (dTime != 0.0)
      loadDirection = (dTime < 0.0) ? -1 : 1;
  }

  return result;
}

int
StaticIntegrator::revertToStart(void)
{
  this->forgetPathStep();
  loadDirection = 0;
  return 0;
}

bool
StaticIntegrator::getPrescribedDOF(int &node, int &dof) const
{
  return false;
}

bool
StaticIntegrator::followsPath(void) const
{
  return false;
}

StaticIntegrator::EquationTerms
StaticIntegrator::getTerms(DOF_Group &theGroup, int dof)
{
  EquationTerms terms;
  const ID &id = theGroup.getID();
  const Matrix *T = theGroup.getT();

  if (T == 0) {
    if (dof >= 0 && dof < id.Size() && id(dof) >= 0)
      terms.push_back(std::make_pair(id(dof), 1.0));
  } else if (dof >= 0 && dof < T->noRows()) {
    for (int j=0; j<T->noCols() && j<id.Size(); j++)
      if ((*T)(dof,j) != 0.0 && id(j) >= 0)
	terms.push_back(std::make_pair(id(j), (*T)(dof,j)));
  }

  return terms;
}

double
StaticIntegrator::sumTerms(const EquationTerms &terms, const Vector &x)
{
  double sum = 0.0;
  for (size_t i=0; i<terms.size(); i++)
    sum += terms[i].second*x(terms[i].first);
  return sum;
}

int
StaticIntegrator::addLoadSensitivity(Domain &theDomain, LinearSOE &theSOE,
				     int gradNumber, bool withLoadFactor)
{
  int numLoads = 0;
  Vector value(1);
  ID equation(1);

  LoadPattern *thePattern;
  LoadPatternIter &thePatterns = theDomain.getLoadPatterns();
  while ((thePattern = thePatterns()) != 0) {
    // pairs of node and dof, counted from 1; a single entry if there is none
    const Vector &loads = thePattern->getExternalForceSensitivity(gradNumber);
    double factor = withLoadFactor ? thePattern->getLoadFactor() : 1.0;

    for (int i=0; i+1<loads.Size(); i+=2) {
      Node *theNode = theDomain.getNode((int)loads(i));
      if (theNode == 0 || theNode->getDOF_GroupPtr() == 0)
	continue;

      EquationTerms terms = getTerms(*theNode->getDOF_GroupPtr(), (int)loads(i+1)-1);
      for (size_t j=0; j<terms.size(); j++) {
	equation(0) = terms[j].first;
	value(0) = factor*terms[j].second;
	theSOE.addB(value, equation);
      }
      numLoads++;
    }

    // a parameter of the time series: the loads times the derivative of the factor
    double dFactor = withLoadFactor ? thePattern->getFactorSensitivity(theDomain.getCurrentTime()) : 0.0;
    if (dFactor == 0.0)
      continue;

    NodalLoad *theLoad;
    NodalLoadIter &theLoads = thePattern->getNodalLoads();
    while ((theLoad = theLoads()) != 0) {
      Node *theNode = theDomain.getNode(theLoad->getNodeTag());
      const Vector *theReference = theLoad->getReferenceLoad();
      if (theLoad->isLoadConstant() || theReference == 0 ||
	  theNode == 0 || theNode->getDOF_GroupPtr() == 0)
	continue;

      const Vector &load = *theReference;
      for (int dof=0; dof<load.Size(); dof++) {
	if (load(dof) == 0.0)
	  continue;
	EquationTerms terms = getTerms(*theNode->getDOF_GroupPtr(), dof);
	for (size_t j=0; j<terms.size(); j++) {
	  equation(0) = terms[j].first;
	  value(0) = dFactor*load(dof)*terms[j].second;
	  theSOE.addB(value, equation);
	}
      }
      numLoads++;
    }
  }

  return numLoads;
}

void
StaticIntegrator::startSensitivityStep(void)
{
  AnalysisModel *theModel = this->getAnalysisModel();

  if (!atEnd.disp.empty()) {
    // the end of the last step is the start of this one, unless the domain has
    // been set back or gone on without this integrator
    if (theModel != 0 && theModel->getCurrentDomainTime() == atEnd.time)
      std::swap(atStart, atEnd);
    else
      atStart = StateSensitivity();
    atEnd = StateSensitivity();
    missedSensitivities = false;
  } else if (stepCommitted) {
    atStart = StateSensitivity();
    missedSensitivities = (theModel != 0 && theModel->getCurrentDomainTime() == commitTime);
  }

  stepCommitted = false;
}

void
StaticIntegrator::forgetSensitivities(void)
{
  // the domain has those of the last state; they are read when needed
  atStart = StateSensitivity();
  atEnd = StateSensitivity();
}

bool
StaticIntegrator::hasMissedSensitivities(void) const
{
  return missedSensitivities;
}

void
StaticIntegrator::getSensitivityFromDomain(StateSensitivity &theState, int numGrads)
{
  AnalysisModel *theModel = this->getAnalysisModel();
  theState.disp.assign(numGrads, Vector(theModel->getNumEqn()));
  theState.lambda.assign(numGrads, 0.0);

  for (int grad=0; grad<numGrads; grad++) {
    Vector &disp = theState.disp[grad];

    DOF_Group *theGroup;
    DOF_GrpIter &theGroups = theModel->getDOFs();
    while ((theGroup = theGroups()) != 0) {
      const ID &id = theGroup->getID();
      const Vector &values = theGroup->getDispSensitivity(grad);
      for (int i=0; i<id.Size() && i<values.Size(); i++)
	if (id(i) >= 0)
	  disp(id(i)) = values(i);
    }

    LoadPattern *thePattern;
    LoadPatternIter &thePatterns = theModel->getDomainPtr()->getLoadPatterns();
    while ((thePattern = thePatterns()) != 0) {
      double value = thePattern->getLoadFactorSensitivity(grad);
      if (value != 0.0 && !thePattern->isLoadConstant())
	theState.lambda[grad] = value;
    }
  }
}

int
StaticIntegrator::getLoadFactorSensitivity(const Vector &v, const Vector &uhat,
					   const Vector &startU, double startLambda,
					   double &dLambda)
{
  dLambda = startLambda;
  return 0;
}

int
StaticIntegrator::computePathSensitivities(const Vector &phat)
{
  AnalysisModel *theModel = this->getAnalysisModel();
  LinearSOE *theSOE = this->getLinearSOE();
  if (theModel == 0 || theSOE == 0) {
    opserr << "WARNING StaticIntegrator::computePathSensitivities() - no AnalysisModel or LinearSOE has been set\n";
    return -1;
  }

  Domain *theDomain = theModel->getDomainPtr();
  int numGrads = theDomain->getNumParameters();

  // before the new ones are kept in the domain
  if ((int)atStart.disp.size() != numGrads)
    this->getSensitivityFromDomain(atStart, numGrads);

  atEnd.disp.assign(numGrads, Vector(theModel->getNumEqn()));
  atEnd.lambda.assign(numGrads, 0.0);
  atEnd.time = theModel->getCurrentDomainTime();

  // the tangent of the converged state, whatever the iterations have used
  if (this->formTangent(CURRENT_TANGENT) < 0)
    return -1;
  theSOE->setB(phat);
  if (theSOE->solve() < 0)
    return -1;
  const Vector uhat(theSOE->getX());

  Parameter *theParam;
  ParameterIter &allParams = theDomain->getParameters();
  while ((theParam = allParams()) != 0)
    theParam->activate(false);

  ParameterIter &theParams = theDomain->getParameters();
  while ((theParam = theParams()) != 0) {
    int grad = theParam->getGradIndex();
    if (grad < 0 || grad >= numGrads)
      continue;

    theParam->activate(true);

    // the derivative at a constant load factor
    theSOE->zeroB();
    sensitivityOf = grad;
    int result = this->addElementSensitivity(*theModel, *theSOE);
    sensitivityOf = -1;
    addLoadSensitivity(*theDomain, *theSOE, grad, true);
    if (result == 0)
      result = theSOE->solve();

    if (result >= 0) {
      Vector &dudh = atEnd.disp[grad];
      double &dLambda = atEnd.lambda[grad];
      dudh = theSOE->getX();
      result = this->getLoadFactorSensitivity(dudh, uhat, atStart.disp[grad],
					      atStart.lambda[grad], dLambda);
      if (result == 0) {
	dudh.addVector(1.0, uhat, dLambda);

	DOF_Group *theGroup;
	DOF_GrpIter &theGroups = theModel->getDOFs();
	while ((theGroup = theGroups()) != 0)
	  theGroup->saveDispSensitivity(dudh, grad, numGrads);

	LoadPattern *thePattern;
	LoadPatternIter &thePatterns = theDomain->getLoadPatterns();
	while ((thePattern = thePatterns()) != 0)
	  if (!thePattern->isLoadConstant())
	    thePattern->saveLoadFactorSensitivity(dLambda, grad, numGrads);

	// the history variables of the materials, while the parameter is active
	FE_Element *theEle;
	FE_EleIter &theEles = theModel->getFEs();
	while ((theEle = theEles()) != 0)
	  theEle->commitSensitivity(grad, numGrads);
      }
    }

    theParam->activate(false);

    if (result < 0) {
      opserr << "WARNING StaticIntegrator::computePathSensitivities() - failed for parameter ";
      opserr << theParam->getTag() << endln;
      atEnd = StateSensitivity();
      return -1;
    }
  }

  return 0;
}

int
StaticIntegrator::commitPathStep(const Vector *deltaUstep)
{
  int result = this->StaticIntegrator::commit();
  if (result < 0 || deltaUstep == 0)
    return result;

  if (lastPathStep == 0 || lastPathStep->Size() != deltaUstep->Size()) {
    delete lastPathStep;
    lastPathStep = new Vector(*deltaUstep);
  } else
    *lastPathStep = *deltaUstep;

  return result;
}

int
StaticIntegrator::pathDirection(const Vector &deltaUhat, const Vector &phat)
{
  if (lastPathStep != 0 && lastPathStep->Size() == deltaUhat.Size()) {
    double along = (*lastPathStep)^deltaUhat;
    if (along > 0.0)
      return 1;
    if (along < 0.0)
      return -1;
  } else {
    int direction = this->directionFromDomain(deltaUhat, phat);
    if (direction != 0)
      return direction;
  }

  // no step to go on from: keep the direction of the load. It is that of the
  // last committed step: a step that failed says nothing
  return (loadDirection < 0) ? -1 : 1;
}

int
StaticIntegrator::directionFromDomain(const Vector &deltaUhat, const Vector &phat)
{
  AnalysisModel *theModel = this->getAnalysisModel();
  LinearSOE *theSOE = this->getLinearSOE();
  Domain *theDomain = (theModel != 0) ? theModel->getDomainPtr() : 0;
  if (theDomain == 0 || theSOE == 0)
    return 0;

  const Domain::StaticStep *last = theDomain->getStaticStep();
  if (last == 0)
    return 0;

  if (theDomain->isPartOfModel()) {
    opserr << "WARNING StaticIntegrator - in a parallel program a new integrator does not know the";
    opserr << " direction of the last step: it starts by increasing the load\n";
    return 0;
  }

  // the last step along deltaUhat, node by node: the equations of this
  // analysis may have another order and other constraints than those of the last
  double along = 0.0;
  size_t start = 0;
  Node *theNode;
  NodeIter &theNodes = theDomain->getNodes();
  while ((theNode = theNodes()) != 0) {
    int numDOF = theNode->getNumberDOF();
    if (start + numDOF > last->disp.size())
      return 0;
    DOF_Group *theGroup = theNode->getDOF_GroupPtr();
    if (theGroup != 0) {
      const ID &id = theGroup->getID();
      Vector u(id.Size());
      for (int i=0; i<id.Size(); i++)
	if (id(i) >= 0)
	  u(i) = deltaUhat(id(i));
      const Matrix *T = theGroup->getT();
      if (T != 0) {
	Vector full(T->noRows());
	full.addMatrixVector(0.0, *T, u, 1.0);
	u = full;
      }
      for (int i=0; i<numDOF && i<u.Size(); i++)
	along += last->disp[start+i]*u(i);
    }
    start += numDOF;
  }

  if (along == 0.0)
    return 0;
  if (along > 0.0)
    return 1;                      // to go on is to increase the load
  if (last->followedPath)
    return -1;

  // To go on is to decrease the load. That is the path beyond a limit point,
  // where the tangent has a negative eigenvalue; where it has none the model was
  // being unloaded, and the load increases as at the start of any analysis.
  // What tells is the entry of the inverse of K at the prescribed dof c, the
  // flexibility there: det K = det(K without c) / inv(K)(c,c). Where K without c
  // is positive definite, the model being stable with c held, inv(K)(c,c) < 0
  // exactly if K has a negative eigenvalue, also where the loaded point moves
  // back (a snap-back) and phat^deltaUhat > 0. Beyond a bifurcation K without c
  // is indefinite too. There the sign still changes at the limit point of the
  // path that is followed, and between the two the load goes on to increase.
  // A tied dof is the sum c of several unknowns: c'inv(K)c.
  if (last->dof >= 0) {
    Node *held = theDomain->getNode(last->node);
    EquationTerms terms;
    if (held != 0 && held->getDOF_GroupPtr() != 0)
      terms = getTerms(*held->getDOF_GroupPtr(), last->dof);
    if (terms.empty()) {
      opserr << "WARNING StaticIntegrator - the dof prescribed in the last step is not in the equations:";
      opserr << " the new integrator starts by increasing the load\n";
      return 1;
    }

    Vector unit(deltaUhat.Size());
    for (size_t i=0; i<terms.size(); i++)
      unit(terms[i].first) += terms[i].second;
    theSOE->setB(unit);
    if (theSOE->solve() < 0) {
      opserr << "WARNING StaticIntegrator - failed in the solver for the direction of the last step:";
      opserr << " the new integrator starts by increasing the load\n";
      return 0;
    }
    return (sumTerms(terms, theSOE->getX()) < 0.0) ? -1 : 1;
  }

  if ((phat^deltaUhat) < 0.0)
    return -1;

  opserr << "WARNING StaticIntegrator - the last step decreased the load: the new integrator starts";
  opserr << " by increasing it, as the stiffness along the load is positive\n";
  return 1;
}

void
StaticIntegrator::forgetPathStep(void)
{
  delete lastPathStep;
  lastPathStep = 0;
}

bool
StaticIntegrator::hasPathStep(void) const
{
  return lastPathStep != 0;
}

int
StaticIntegrator::lastLoadDirection(void) const
{
  return loadDirection;
}

int
StaticIntegrator::formEleTangent(FE_Element *theEle)
{
  if (statusFlag == CURRENT_TANGENT) {
    theEle->zeroTangent();
    theEle->addKtToTang();
  } else if (statusFlag == INITIAL_TANGENT) {
    theEle->zeroTangent();
    theEle->addKiToTang();
  } else if (statusFlag == HALL_TANGENT)  {
    theEle->zeroTangent();
    theEle->addKtToTang(cFactor);
    theEle->addKiToTang(iFactor);
  } 

    return 0;
}    

int
StaticIntegrator::formEleResidual(FE_Element *theEle)
{
    // only elements residual needed
    theEle->zeroResidual();
    if (sensitivityOf >= 0)
      theEle->addResistingForceSensitivity(sensitivityOf);
    else
      theEle->addRtoResidual();
         return 0;
}    

int
StaticIntegrator::formNodTangent(DOF_Group *theDof)
{
    // should never be called
    opserr << "StaticIntegrator::formNodTangent() -";
    opserr << " this method should never have been called!\n";
    return -1;
}    

int
StaticIntegrator::formNodUnbalance(DOF_Group *theDof)
{
    // only nodes unbalance need be added
    theDof->zeroUnbalance();
    theDof->addPtoUnbalance();
    return 0;
}    


int
StaticIntegrator::formEleTangentSensitivity(FE_Element *theEle,int gradNumber)
{
 
  if (statusFlag == CURRENT_TANGENT) {
    theEle->zeroTangent();
  } else if (statusFlag == INITIAL_TANGENT) {
    theEle->zeroTangent();
    theEle->addKiToTang();
  } 
  
    return 0;
}    

