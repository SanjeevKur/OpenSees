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
#include <SP_Constraint.h>
#include <SP_ConstraintIter.h>
#include <FE_Element.h>
#include <FE_EleIter.h>
#include <DOF_Group.h>
#include <DOF_GrpIter.h>
#include <LoadPattern.h>
#include <LoadPatternIter.h>
#include <Parameter.h>
#include <ParameterIter.h>
#include <map>

StaticIntegrator::StaticIntegrator(int clasTag)
 :IncrementalIntegrator(clasTag), loadChangeWork(0.0), ownPathStep(false),
  stepCommitted(false), commitTime(0.0), missedSensitivities(false), sensitivityOf(-1)
{

    // for subclasses
}

StaticIntegrator::~StaticIntegrator()
{

}

int
StaticIntegrator::commit(void)
{
  AnalysisModel *theModel = this->getAnalysisModel();
  Domain *theDomain = (theModel != 0) ? theModel->getDomainPtr() : 0;
  if (theDomain == 0)
    return this->IncrementalIntegrator::commit();

  int result = this->IncrementalIntegrator::commit();
  if (result >= 0) {
    stepCommitted = true;
    commitTime = theDomain->getCurrentTime();
    pathStep.clear();                 // see commitPathStep()
  }

  return result;
}

int
StaticIntegrator::revertToStart(void)
{
  pathStep.clear();
  ownPathStep = false;
  return 0;
}

StaticIntegrator::EquationTerms
StaticIntegrator::getTerms(Domain &theDomain, Node &theNode, int dof, bool &imposed)
{
  imposed = false;
  EquationTerms terms;
  DOF_Group *theGroup = theNode.getDOF_GroupPtr();
  if (theGroup == 0)
    return terms;
  const ID &id = theGroup->getID();
  const Matrix *T = theGroup->getT();

  if (T == 0) {
    if (dof >= 0 && dof < id.Size() && id(dof) >= 0)
      terms.push_back(std::make_pair(id(dof), 1.0));
  } else if (dof >= 0 && dof < T->noRows()) {
    // a dof with a support does not move, although it is tied
    SP_ConstraintIter &theSPs = theDomain.getDomainAndLoadPatternSPs();
    SP_Constraint *theSP;
    while ((theSP = theSPs()) != 0)
      if (theSP->getNodeTag() == theNode.getTag() && theSP->getDOF_Number() == dof)
	return terms;
    for (int j=0; j<T->noCols() && j<id.Size(); j++)
      if ((*T)(dof,j) != 0.0) {
	if (id(j) >= 0)
	  terms.push_back(std::make_pair(id(j), (*T)(dof,j)));
	else
	  imposed = true;
      }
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

void
StaticIntegrator::addLoadSensitivity(AnalysisModel &theModel, LinearSOE &theSystem,
				     int grad, bool lambdaIsUnknown)
{
  Domain *theDomain = theModel.getDomainPtr();

  Node *theNode;
  NodeIter &theNodes = theDomain->getNodes();
  while ((theNode = theNodes()) != 0)
    theNode->zeroUnbalancedLoad();

  LoadPattern *thePattern;
  LoadPatternIter &thePatterns = theDomain->getLoadPatterns();
  while ((thePattern = thePatterns()) != 0) {
    thePattern->applyLoadSensitivity(theDomain->getCurrentTime());
    if (!lambdaIsUnknown || thePattern->isLoadConstant())
      thePattern->applyLoadFactorSensitivity(grad, theDomain->getCurrentTime());
  }

  DOF_Group *theGroup;
  DOF_GrpIter &theGroups = theModel.getDOFs();
  while ((theGroup = theGroups()) != 0)
    theSystem.addB(theGroup->getUnbalance(this), theGroup->getID());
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

  int failed = 0;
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
    this->addLoadSensitivity(*theModel, *theSOE, grad, true);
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
      failed = -1;
      break;
    }
  }

  // put the loads back on the nodes, see addLoadSensitivity()
  theDomain->applyLoad(theDomain->getCurrentTime());

  return failed;
}

void
StaticIntegrator::setPredictorLoad(double dLambda, const Vector &phat)
{
  predictorLoad = phat;
  predictorLoad *= dLambda;
}

void
StaticIntegrator::setLoadChange(double dLambda, const Vector &phat, const Vector &dU)
{
  loadChangeWork = dLambda*(phat ^ dU);
}

double
StaticIntegrator::getPredictorLoadNorm(int normType) const
{
  return predictorLoad.Size() > 0 ? predictorLoad.pNorm(normType) : 0.0;
}

void
StaticIntegrator::formReferenceLoad(Vector &phat)
{
  AnalysisModel *theModel = this->getAnalysisModel();
  LinearSOE *theSystem = this->getLinearSOE();
  double lambda = theModel->getCurrentDomainTime();

  theModel->applyLoadDomain(lambda + 1.0);
  this->formUnbalance();
  phat = theSystem->getB();

  theModel->applyLoadDomain(lambda);
  this->formUnbalance();
  phat.addVector(1.0, theSystem->getB(), -1.0);
}

int
StaticIntegrator::commitPathStep(const Vector *deltaUstep)
{
  int result = this->StaticIntegrator::commit();
  if (result < 0 || deltaUstep == 0)
    return result;

  pathStep.resize(deltaUstep->Size());
  for (int i=0; i<deltaUstep->Size(); i++)
    pathStep[i] = (*deltaUstep)(i);
  lastStart = thisStart;
  ownPathStep = true;

  return result;
}

int
StaticIntegrator::pathDirection(const Vector &deltaUhat, const Vector &phat, bool startFromDeterminant, bool negative)
{
  LinearSOE *theSystem = this->getLinearSOE();
  PathStart start;
  start.determinant = (theSystem != 0) ? theSystem->getDeterminantSign() : 0;
  start.work = ((phat^deltaUhat) < 0.0) ? -1 : 1;

  if (negative || pathStep.empty() || (int)pathStep.size() != deltaUhat.Size()) {
    // no step to go on from
    if (startFromDeterminant && start.determinant != 0) {
      start.direction = start.determinant;
      for (size_t i=0; i<pathDOFs.size(); i++)
	if (pathDOFs[i].second < 0)   // each multiplier changes the sign
	  start.direction = -start.direction;
    }
    if (negative)
      start.direction = -start.direction;

  } else {
    double along = 0.0;
    for (int i=0; i<deltaUhat.Size(); i++)
      along += pathStep[i]*deltaUhat(i);

    if (along != 0.0)
      start.direction = (along < 0.0) ? -1 : 1;
    else
      start.direction = lastStart.direction;

    if (start.determinant != 0 && lastStart.determinant != 0) {
      if (start.determinant == lastStart.determinant)
	start.direction = lastStart.direction;
      else if (start.work != lastStart.work)
	start.direction = -lastStart.direction;
    }
  }

  thisStart = start;
  return start.direction;
}

void
StaticIntegrator::startPath(const Vector &phat)
{
  int numEqn = phat.Size();
  std::vector<std::pair<int, int> > theDOFs(numEqn, std::make_pair(0, -1));

  // a tied dof moves with the equation of another one, which stands for both
  Domain *theDomain = this->getAnalysisModel()->getDomainPtr();
  NodeIter &theNodes = theDomain->getNodes();
  Node *theNode;
  while ((theNode = theNodes()) != 0) {
    DOF_Group *theGroup = theNode->getDOF_GroupPtr();
    if (theGroup == 0)
      continue;
    const ID &id = theGroup->getID();
    const Matrix *T = theGroup->getT();
    int numDOF = (T == 0) ? id.Size() : T->noRows();
    for (int i=0; i<numDOF; i++) {
      int eqn = -1;
      if (T == 0)
	eqn = id(i);
      else {
	int numTerms = 0;
	for (int j=0; j<T->noCols() && j<id.Size(); j++)
	  if ((*T)(i,j) != 0.0) {
	    numTerms++;
	    eqn = ((*T)(i,j) == 1.0) ? id(j) : -1;
	  }
	if (numTerms != 1)
	  eqn = -1;
      }
      if (eqn >= 0 && eqn < numEqn && theDOFs[eqn].second < 0)
	theDOFs[eqn] = std::make_pair(theNode->getTag(), i);
    }
  }

  if (!pathStep.empty()) {
    std::vector<double> step(pathStep), load(pathLoad);

    if (theDOFs != pathDOFs) {
      std::map<std::pair<int, int>, int> before;
      for (size_t i=0; i<pathDOFs.size() && i<pathStep.size(); i++)
	if (pathDOFs[i].second >= 0)
	  before[pathDOFs[i]] = (int)i;
      step.assign(numEqn, 0.0);
      load.assign(numEqn, 0.0);
      for (int i=0; i<numEqn; i++) {
	std::map<std::pair<int, int>, int>::iterator theDOF = before.find(theDOFs[i]);
	if (theDOF != before.end()) {
	  step[i] = pathStep[theDOF->second];
	  load[i] = pathLoad[theDOF->second];
	}
      }
      lastStart.determinant = 0;      // it was that of other equations
    }

    // under another load the model is on another path
    double old2 = 0.0, new2 = 0.0, both = 0.0;
    for (int i=0; i<numEqn; i++) {
      old2 += load[i]*load[i];
      new2 += phat(i)*phat(i);
      both += load[i]*phat(i);
    }
    if (both > 0.0 && both*both > (1.0-1.0e-6)*old2*new2)
      pathStep = step;
    else
      pathStep.clear();
  }

  pathDOFs = theDOFs;
  pathLoad.resize(numEqn);
  for (int i=0; i<numEqn; i++)
    pathLoad[i] = phat(i);
}

void
StaticIntegrator::continuePath(const StaticIntegrator &previous)
{
  pathStep = previous.pathStep;
  pathLoad = previous.pathLoad;
  pathDOFs = previous.pathDOFs;
  lastStart = previous.lastStart;
}

bool
StaticIntegrator::hasPathStep(void) const
{
  return ownPathStep && !pathStep.empty();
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

