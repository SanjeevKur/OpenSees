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
** ****************************************************************** */

// Description: This file contains the implementation of StartAcceleration, the
// accelerations at the start of a transient analysis. See the header.

#include <StartAcceleration.h>
#include <FE_Element.h>
#include <FE_EleIter.h>
#include <DOF_Group.h>
#include <DOF_GrpIter.h>
#include <LinearSOE.h>
#include <AnalysisModel.h>
#include <Element.h>
#include <Domain.h>
#include <Node.h>
#include <NodeIter.h>
#include <SP_Constraint.h>
#include <SP_ConstraintIter.h>
#include <Matrix.h>
#include <ID.h>
#include <classTags.h>
#include <OPS_Globals.h>
#include <math.h>
#include <float.h>

// how much less than the mass the stiffness is where a DOF has mass
static const double STIFFNESS_PART = 1.0e-10;
// how much larger than the matrix a penalty is; what this leaves of a constraint
// force is found by the next solution
static const double PENALTY_PART = 1.0e6;
static const int MAX_SOLUTIONS = 10;

static double
largest(const Vector &v)
{
    double max = 0.0;
    for (int i=0; i<v.Size(); i++) {
	double value = fabs(v(i));
	if (value != value)               // no number
	    return value;
	if (value > max)
	    max = value;
    }
    return max;
}

StartAcceleration::StartAcceleration()
:TransientIntegrator(0),
 massFactor(0.0), tangMass(0.0), tangStiffness(0.0),
 following(false), hasPenalty(false), numUnknownSPs(0)
{

}

StartAcceleration::~StartAcceleration()
{

}

int
StartAcceleration::formEleTangent(FE_Element *theEle)
{
    theEle->zeroTangent();
    if (tangStiffness != 0.0)
	theEle->addKtToTang(tangStiffness);
    if (tangMass != 0.0)
	theEle->addMtoTang(tangMass);
    return 0;
}

int
StartAcceleration::formNodTangent(DOF_Group *theDof)
{
    theDof->zeroTangent();
    if (tangMass != 0.0)
	theDof->addMtoTang(tangMass);
    return 0;
}

int
StartAcceleration::formEleResidual(FE_Element *theEle)
{
    theEle->zeroResidual();
    if (following)
	theEle->addM_Force(remaining);
    else
	theEle->addRIncInertiaToResidual();
    theEle->addKtAccelToResidual(1.0/massFactor);
    return 0;
}

int
StartAcceleration::formNodUnbalance(DOF_Group *theDof)
{
    if (following == false)
	return this->TransientIntegrator::formNodUnbalance(theDof);

    theDof->zeroUnbalance();
    theDof->addM_Force(remaining);
    return 0;
}

const Vector &
StartAcceleration::getVel(void)
{
    return velocity;
}

int
StartAcceleration::compute(void)
{
    AnalysisModel *theModel = this->getAnalysisModel();
    LinearSOE *theSOE = this->getLinearSOE();
    if (theModel == 0 || theSOE == 0 || theModel->getDomainPtr() == 0) {
	opserr << "WARNING startAcceleration - no model or system of equations\n";
	return -1;
    }

    // each process of these holds a part of the forces and masses only
    switch (theSOE->getClassTag()) {
    case LinSOE_TAGS_PetscSOE:
    case LinSOE_TAGS_ShadowPetscSOE:
    case LinSOE_TAGS_ActorPetscSOE:
    case LinSOE_TAGS_DistributedBandGenLinSOE:
    case LinSOE_TAGS_DistributedBandSPDLinSOE:
    case LinSOE_TAGS_DistributedProfileSPDLinSOE:
    case LinSOE_TAGS_DistributedSparseGenColLinSOE:
    case LinSOE_TAGS_DistributedSparseGenRowLinSOE:
    case LinSOE_TAGS_DistributedDiagonalSOE:
    case LinSOE_TAGS_MumpsParallelSOE:
    case LinSOE_TAGS_MPIDiagonalSOE:
	opserr << "WARNING startAcceleration - not available with a parallel system of equations\n";
	return -1;
    default:
	break;
    }

    int size = theSOE->getNumEqn();
    massDiagonal.resize(size);
    diagonal.resize(size);
    accel.resize(size);
    velocity.resize(size);

    if (this->applyState() < 0)
	return -2;

    if (size == 0) {
	this->report();
	return 0;
    }

    // the stiffest DOF with mass sets the factor of the mass
    Vector stiffnessDiagonal(size);
    if (this->formDiagonal(1.0, 0.0, massDiagonal) < 0 ||
	this->formDiagonal(0.0, 1.0, stiffnessDiagonal) < 0)
	return -3;

    double stiffest = 0.0;
    for (int i=0; i<size; i++)
	if (massDiagonal(i) > 0.0 && fabs(stiffnessDiagonal(i)) > stiffest*massDiagonal(i))
	    stiffest = fabs(stiffnessDiagonal(i))/massDiagonal(i);

    double largestMass = largest(massDiagonal);
    if (largestMass == 0.0) {
	opserr << "WARNING startAcceleration - the model has no mass\n";
	return -4;
    }
    if (stiffest == 0.0) {
	double largestStiffness = largest(stiffnessDiagonal);
	stiffest = (largestStiffness > 0.0) ? largestStiffness/largestMass : 1.0;
    }
    massFactor = stiffest/STIFFNESS_PART;

    for (int i=0; i<size; i++)
	diagonal(i) = massFactor*massDiagonal(i) + fabs(stiffnessDiagonal(i));

    if (this->formMatrix() < 0)
	return -5;

    // forces without the constraints' own, which the solution finds anew
    Vector load(size);
    const Vector *modalValues = theModel->getModalDampingFactors();
    if (modalValues != 0) {
	theSOE->zeroB();
	if (this->addModalDampingForce(modalValues) < 0)
	    return -6;
	load = theSOE->getB();
    }

    Vector imposed(accel);
    following = false;
    if (this->solve(load) < 0)
	return -7;

    // DOFs without mass now hold their displacement to balance, not an
    // acceleration: let the inertia forces found move them
    DOF_GrpIter &theDOFs = theModel->getDOFs();
    DOF_Group *dofPtr;
    bool noMass = false;
    while ((dofPtr = theDOFs()) != 0) {
	const ID &id = dofPtr->getID();
	for (int i=0; i<id.Size(); i++)
	    if (id(i) >= 0 && dofPtr->getNodeTag() != -1 && massDiagonal(id(i)) == 0.0)
		noMass = true;
    }

    if (noMass) {
	massAccel = accel;
	accel = imposed;
	load.Zero();
	following = true;
	if (this->solve(load) < 0)
	    return -8;
    }

    this->report();
    return 0;
}

// the loads, the supports' motion and the velocities at the present time
int
StartAcceleration::applyState(void)
{
    AnalysisModel *theModel = this->getAnalysisModel();
    Domain *theDomain = theModel->getDomainPtr();

    // only what the supports impose is known of the accelerations
    NodeIter &theNodes = theDomain->getNodes();
    Node *nodePtr;
    while ((nodePtr = theNodes()) != 0) {
	Vector zero(nodePtr->getNumberDOF());
	nodePtr->setTrialAccel(zero);
    }

    if (theModel->updateDomain(theModel->getCurrentDomainTime(), 0.0) < 0) {
	opserr << "WARNING startAcceleration - failed to apply the loads at the start\n";
	return -1;
    }

    numUnknownSPs = 0;
    SP_ConstraintIter &theSPs = theDomain->getDomainAndLoadPatternSPs();
    SP_Constraint *spPtr;
    while ((spPtr = theSPs()) != 0) {
	double value = 0.0;
	if (spPtr->getAcceleration(value) == false)
	    numUnknownSPs++;
	nodePtr = theDomain->getNode(spPtr->getNodeTag());
	int dof = spPtr->getDOF_Number();
	if (value != 0.0 && nodePtr != 0 && dof >= 0 && dof < nodePtr->getNumberDOF()) {
	    Vector a(nodePtr->getTrialAccel());
	    a(dof) = value;
	    nodePtr->setTrialAccel(a);
	}
    }

    accel.Zero();
    velocity.Zero();
    DOF_GrpIter &theDOFs = theModel->getDOFs();
    DOF_Group *dofPtr;
    while ((dofPtr = theDOFs()) != 0) {
	if (dofPtr->getNodeTag() == -1)     // the multipliers of a constraint
	    continue;
	const ID &id = dofPtr->getID();
	const Vector &vel = dofPtr->getTrialVel();
	for (int i=0; i<id.Size(); i++)
	    if (id(i) >= 0)
		velocity(id(i)) = vel(i);
	const Vector &acc = dofPtr->getTrialAccel();
	for (int i=0; i<id.Size(); i++)
	    if (id(i) >= 0)
		accel(id(i)) = acc(i);
    }

    // the nodes tied to others move with them; the elements take the velocities
    theModel->setVel(velocity);
    theModel->setAccel(accel);
    if (theModel->updateDomain() < 0) {
	opserr << "WARNING startAcceleration - failed to update the elements at the start\n";
	return -2;
    }

    return 0;
}

int
StartAcceleration::formDiagonal(double mass, double stiffness, Vector &result)
{
    AnalysisModel *theModel = this->getAnalysisModel();
    tangMass = mass;
    tangStiffness = stiffness;
    result.Zero();

    DOF_GrpIter &theDOFs = theModel->getDOFs();
    DOF_Group *dofPtr;
    while ((dofPtr = theDOFs()) != 0) {
	const Matrix &tang = dofPtr->getTangent(this);
	const ID &id = dofPtr->getID();
	for (int i=0; i<id.Size(); i++)
	    if (id(i) >= 0)
		result(id(i)) += tang(i,i);
    }

    FE_EleIter &theEles = theModel->getFEs();
    FE_Element *elePtr;
    while ((elePtr = theEles()) != 0) {
	Element *theElement = elePtr->getElement();
	if (theElement == 0)
	    continue;
	if (theElement->isSubdomain()) {
	    opserr << "WARNING startAcceleration - not available with subdomains\n";
	    return -1;
	}
	const Matrix &tang = elePtr->getTangent(this);
	const ID &id = elePtr->getID();
	for (int i=0; i<id.Size(); i++)
	    if (id(i) >= 0)
		result(id(i)) += tang(i,i);
    }

    return 0;
}

// brings the matrix of a constraint to the size of the matrix it stands in
double
StartAcceleration::constraintFactor(FE_Element *theEle, bool &isPenalty)
{
    const Matrix &tang = theEle->getTangent(this);
    const ID &id = theEle->getID();

    double own = 0.0, ownDiagonal = 0.0, wanted = 0.0;
    for (int i=0; i<id.Size(); i++) {
	if (fabs(tang(i,i)) > ownDiagonal)
	    ownDiagonal = fabs(tang(i,i));
	for (int j=0; j<id.Size(); j++)
	    if (fabs(tang(i,j)) > own)
		own = fabs(tang(i,j));
	if (id(i) >= 0 && diagonal(id(i)) > wanted)
	    wanted = diagonal(id(i));
    }
    if (wanted == 0.0)
	wanted = largest(diagonal);

    // the matrix of a Lagrange multiplier has nothing on its diagonal
    isPenalty = (ownDiagonal > 0.0);
    if (own == 0.0)
	return 0.0;
    return isPenalty ? PENALTY_PART*wanted/ownDiagonal : wanted/own;
}

int
StartAcceleration::formMatrix(void)
{
    AnalysisModel *theModel = this->getAnalysisModel();
    LinearSOE *theSOE = this->getLinearSOE();
    int result = 0;

    tangMass = massFactor;
    tangStiffness = 1.0;
    hasPenalty = false;
    theSOE->zeroA();

    DOF_GrpIter &theDOFs = theModel->getDOFs();
    DOF_Group *dofPtr;
    while ((dofPtr = theDOFs()) != 0)
	if (theSOE->addA(dofPtr->getTangent(this), dofPtr->getID()) < 0)
	    result = -1;

    FE_EleIter &theEles = theModel->getFEs();
    FE_Element *elePtr;
    while ((elePtr = theEles()) != 0) {
	double fact = 1.0;
	if (elePtr->getElement() == 0) {
	    bool isPenalty;
	    fact = this->constraintFactor(elePtr, isPenalty);
	    if (isPenalty)
		hasPenalty = true;
	}
	if (theSOE->addA(elePtr->getTangent(this), elePtr->getID(), fact) < 0)
	    result = -2;
    }

    if (result < 0)
	opserr << "WARNING startAcceleration - the system of equations did not take the matrix\n";

    return result;
}

// p - f - C v - M a - e K a for the trial state of the nodes; in the second
// solution M a1 - M a - e K a, a1 the first one. size gets the sum of the parts
// without their signs.
int
StartAcceleration::addForces(Vector &sum, Vector &size)
{
    AnalysisModel *theModel = this->getAnalysisModel();
    if (following) {
	remaining = massAccel;
	remaining -= accel;
    }

    DOF_GrpIter &theDOFs = theModel->getDOFs();
    DOF_Group *dofPtr;
    while ((dofPtr = theDOFs()) != 0) {
	const Vector &force = dofPtr->getUnbalance(this);
	const ID &id = dofPtr->getID();
	for (int i=0; i<id.Size(); i++)
	    if (id(i) >= 0) {
		sum(id(i)) += force(i);
		size(id(i)) += fabs(force(i));
	    }
    }

    FE_EleIter &theEles = theModel->getFEs();
    FE_Element *elePtr;
    while ((elePtr = theEles()) != 0) {
	if (elePtr->getElement() == 0)
	    continue;
	const Vector &force = elePtr->getResidual(this);
	const ID &id = elePtr->getID();
	for (int i=0; i<id.Size(); i++)
	    if (id(i) >= 0) {
		sum(id(i)) += force(i);
		size(id(i)) += fabs(force(i));
	    }
    }

    return 0;
}

// accel: what is known of the accelerations at the call, the solution after it
int
StartAcceleration::solve(const Vector &load)
{
    AnalysisModel *theModel = this->getAnalysisModel();
    LinearSOE *theSOE = this->getLinearSOE();
    int size = accel.Size();

    Vector held(size);        // the forces of the penalty constraints so far
    double first = 0.0;

    for (int k=0; k<=MAX_SOLUTIONS; k++) {
	theModel->setAccel(accel);

	Vector force(load), parts(size), penalty(size);
	if (this->addForces(force, parts) < 0)
	    return -1;

	FE_EleIter &theEles = theModel->getFEs();
	FE_Element *elePtr;
	while ((elePtr = theEles()) != 0) {
	    if (elePtr->getElement() != 0)
		continue;
	    bool isPenalty;
	    double fact = this->constraintFactor(elePtr, isPenalty)/massFactor;
	    const Vector *residual = elePtr->getAccelResidual(accel);
	    if (residual == 0) {
		opserr << "WARNING startAcceleration - not available with a constraint of this kind\n";
		return -2;
	    }
	    const ID &id = elePtr->getID();
	    for (int i=0; i<id.Size(); i++)
		if (id(i) >= 0) {
		    double part = fact*(*residual)(i);
		    if (isPenalty)
			penalty(id(i)) += part;
		    else
			force(id(i)) += part;
		    parts(id(i)) += fabs(part);
		}
	}

	if (k > 0)
	    held += penalty;
	force += held;
	force += penalty;
	for (int i=0; i<size; i++)
	    parts(i) += fabs(held(i)) + fabs(load(i));

	double left = largest(force);
	double rounding = 1.0e-12*largest(parts);
	if (!(left <= DBL_MAX))
	    break;
	if (k == 0)
	    first = left;
	if (left == 0.0)
	    return 0;
	if (k >= (hasPenalty ? 2 : 1) && left <= 1.0e-8*first + rounding)
	    return 0;
	if (k == MAX_SOLUTIONS)
	    break;

	theSOE->setB(force);
	if (theSOE->solve() < 0)
	    break;
	accel.addVector(1.0, theSOE->getX(), massFactor);
    }

    this->reportNoSolution();
    return -3;
}

void
StartAcceleration::reportNoSolution(void)
{
    opserr << "WARNING startAcceleration - no solution for the accelerations";

    DOF_GrpIter &theDOFs = this->getAnalysisModel()->getDOFs();
    DOF_Group *dofPtr;
    while ((dofPtr = theDOFs()) != 0) {
	const ID &id = dofPtr->getID();
	for (int i=0; i<id.Size(); i++)
	    if (id(i) >= 0 && dofPtr->getNodeTag() != -1 && diagonal(id(i)) == 0.0) {
		opserr << ": DOF " << i+1 << " of node " << dofPtr->getNodeTag();
		opserr << " has neither mass nor stiffness\n";
		return;
	    }
    }

    opserr << ": DOFs without mass can move freely, or the system of equations";
    opserr << " cannot hold the matrix of the model\n";
}

void
StartAcceleration::report(void)
{
    double max = 0.0;
    int node = 0, dof = 0;
    NodeIter &theNodes = this->getAnalysisModel()->getDomainPtr()->getNodes();
    Node *nodePtr;
    while ((nodePtr = theNodes()) != 0) {
	const Vector &a = nodePtr->getTrialAccel();
	for (int i=0; i<a.Size(); i++)
	    if (fabs(a(i)) > max) {
		max = fabs(a(i));
		node = nodePtr->getTag();
		dof = i+1;
	    }
    }

    opserr << "startAcceleration: largest acceleration " << max;
    if (node != 0 || dof != 0)
	opserr << " at DOF " << dof << " of node " << node;
    opserr << endln;
    if (numUnknownSPs > 0) {
	opserr << "startAcceleration: " << numUnknownSPs << " displacement(s) imposed by sp in a load";
	opserr << " pattern are taken to start without acceleration\n";
    }
}

int
StartAcceleration::update(const Vector &deltaU)
{
    return -1;
}

int
StartAcceleration::sendSelf(int commitTag, Channel &theChannel)
{
    return -1;
}

int
StartAcceleration::recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker)
{
    return -1;
}

void
StartAcceleration::Print(OPS_Stream &s, int flag)
{
    s << "StartAcceleration\n";
}
