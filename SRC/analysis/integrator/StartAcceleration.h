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

#ifndef StartAcceleration_h
#define StartAcceleration_h

// Description: The accelerations at the start of a transient analysis. A
// transient integrator begins with the accelerations the nodes hold, normally 0.
// When the start is not in balance (a load, a displacement or a velocity at the
// start) the equation of motion gives others,
//
//     M a = p - f(u) - C v,
//
// and with 0 in their place a method of second order is of first order only.
//
// M alone is singular where DOFs have no mass. The matrix used is M + e K with an
// e so small that e K changes no DOF with mass (1e-10 of the stiffest one): the
// tangent of a step in the limit of no length. Where a DOF has no mass, e K is
// what is left. The first solution then holds the condensation of these DOFs,
//
//     M a = r - K_sm inv(K_mm) r_m,
//
// and a second one, with the inertia forces M a as its only load, gives them the
// accelerations with which they follow the others. The loads and the forces of
// the elements stay out of it: e K a is so small that it would drown in their
// rounding. The matrix has the pattern of a step's tangent and the constraints of
// any handler. The constraints hold for
// the accelerations: they are scaled to the matrix, and the forces of penalty
// constraints, however large, are found by repeating the solution.
//
// This is no integrator an analysis runs with: DirectIntegrationAnalysis uses it
// for its command startAcceleration.

#include <TransientIntegrator.h>
#include <Vector.h>

class StartAcceleration : public TransientIntegrator
{
  public:
    StartAcceleration();
    ~StartAcceleration();

    // leaves the accelerations as the trial ones of the nodes
    int compute(void);

    int formEleTangent(FE_Element *theEle);
    int formNodTangent(DOF_Group *theDof);
    int formEleResidual(FE_Element *theEle);
    int formNodUnbalance(DOF_Group *theDof);
    const Vector &getVel(void);

    int update(const Vector &deltaU);
    int sendSelf(int commitTag, Channel &theChannel);
    int recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker);
    void Print(OPS_Stream &s, int flag = 0);

  private:
    int applyState(void);
    int formDiagonal(double mass, double stiffness, Vector &diagonal);
    int formMatrix(void);
    int addForces(Vector &sum, Vector &size);
    double constraintFactor(FE_Element *theEle, bool &isPenalty);
    int solve(const Vector &load);
    void reportNoSolution(void);
    void report(void);

    Vector massDiagonal;      // of the DOFs of the nodes, by equation
    Vector diagonal;          // of the matrix, without the constraints
    Vector accel;             // the unknowns
    Vector velocity;
    Vector massAccel;         // the first solution, whose M a loads the second
    Vector remaining;         // what accel still lacks of it
    double massFactor;        // the matrix is massFactor M + K
    double tangMass, tangStiffness;
    bool following;           // the second solution
    bool hasPenalty;
    int numUnknownSPs;
};

#endif
