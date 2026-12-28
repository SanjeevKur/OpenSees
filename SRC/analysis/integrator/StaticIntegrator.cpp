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
#include <Matrix.h>
#include <ID.h>
#include <DOF_Group.h>
#include <Channel.h>
#include <FEM_ObjectBroker.h>

#include <Domain.h>
#include <Node.h>
#include <SP_Constraint.h>
#include <SP_ConstraintIter.h>
#include <FE_Element.h>
#include <FE_EleIter.h>
#include <DOF_Group.h>
#include <DOF_GrpIter.h>
#include <LoadPattern.h>
#include <LoadPatternIter.h>

StaticIntegrator::StaticIntegrator(int clasTag)
 :IncrementalIntegrator(clasTag)
{
   
    // for subclasses
}

StaticIntegrator::~StaticIntegrator()
{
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
StaticIntegrator::setPredictorLoad(double dLambda, const Vector &phat)
{
  predictorLoad = phat;
  predictorLoad *= dLambda;
}

double
StaticIntegrator::getPredictorLoadNorm(int normType) const
{
  return predictorLoad.Size() > 0 ? predictorLoad.pNorm(normType) : 0.0;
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

