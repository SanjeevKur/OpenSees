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
                                                                        
// $Revision: 1.1.1.1 $
// $Date: 2000-09-15 08:23:17 $
// $Source: /usr/local/cvs/OpenSees/SRC/analysis/integrator/StaticIntegrator.h,v $
                                                                        
                                                                        
#ifndef StaticIntegrator_h
#define StaticIntegrator_h

// File: ~/analysis/integrator/StaticIntegrator.h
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
// What: "@(#) StaticIntegrator.h, revA"

#include <IncrementalIntegrator.h>
#include <Vector.h>
#include <utility>
#include <vector>

class LinearSOE;
class AnalysisModel;
class DOF_Group;
class FE_Element;
class Vector;


class StaticIntegrator : public IncrementalIntegrator
{
  public:
    StaticIntegrator(int classTag);    

    virtual ~StaticIntegrator();

    // methods which define what the FE_Element and DOF_Groups add
    // to the system of equation object.
    virtual int formEleTangent(FE_Element *theEle);
    virtual int formEleResidual(FE_Element *theEle);
    virtual int formNodTangent(DOF_Group *theDof);        
    virtual int formNodUnbalance(DOF_Group *theDof);    
   virtual int formEleTangentSensitivity(FE_Element *theEle,int gradNumber); 
   
   virtual int newStep(void) =0;

    // commits, and leaves the step to the domain for an integrator made later
    virtual int commit(void);
    // the model is at its start: there is no step to go on from
    virtual int revertToStart(void);

  protected:
    // For the integrators that follow a path. The displacements go on through
    // a limit point of the load, the change of the load does not: the first
    // increment of a step is taken to the side on which the displacements
    // continue the last accepted step.
    // An integrator without a step of its own goes on from the last static step
    // of the domain: along it if an integrator of this kind made it, or if the
    // tangent has a negative eigenvalue; otherwise the load increases.
    int commitPathStep(const Vector *deltaUstep);          // commit, and keep the step
    int pathDirection(const Vector &deltaUhat, const Vector &phat);  // +1 or -1
    void forgetPathStep(void);        // the equations have changed
    bool hasPathStep(void) const;
    int lastLoadDirection(void) const;  // of the last committed step: +1, -1, or 0 before the first

    // the dof whose displacement the integrator prescribes, for those that do
    virtual bool getPrescribedDOF(int &node, int &dof) const;
    // whether the integrator chooses itself to which side the load goes
    virtual bool followsPath(void) const;

    // The displacement of a dof of a node as a sum over the unknowns of the
    // equations: pairs of equation and factor, none if the dof is fixed. With
    // the transformation handler a tied dof has no equation of its own, and the
    // equations of its group are not in the order of the dofs of the node.
    typedef std::vector<std::pair<int, double> > EquationTerms;
    static EquationTerms getTerms(DOF_Group &theGroup, int dof);
    static double sumTerms(const EquationTerms &terms, const Vector &x);

    // Adds the derivative of the nodal loads with respect to a parameter to the
    // right-hand side: of the loads as they act now, with the load factors of
    // their patterns, or of the reference loads. Returns the number of loads
    // that depend on the parameter.
    static int addLoadSensitivity(Domain &theDomain, LinearSOE &theSOE,
				  int gradNumber, bool withLoadFactor);

    // Sensitivities where the load factor is an unknown. In the converged state
    //     K du/dh = dP/dh - dR/dh + phat dlambda/dh ,
    // so du/dh = v + uhat dlambda/dh, with v the derivative at a constant load
    // factor and uhat = K^-1 phat; the equation of the integrator gives
    // dlambda/dh. An integrator calls startSensitivityStep() in its newStep(),
    // and computePathSensitivities() in its computeSensitivities().
    void startSensitivityStep(void);
    void forgetSensitivities(void);   // the equations have changed
    int computePathSensitivities(const Vector &phat);
    // dlambda/dh from v and uhat, and from the derivatives of the displacements
    // and of the load factor at the start of the step. Here: the change of the
    // load factor in the step does not depend on the parameter.
    virtual int getLoadFactorSensitivity(const Vector &v, const Vector &uhat,
					 const Vector &startU, double startLambda,
					 double &dLambda);
    // whether a step since the first has been left without sensitivities
    bool hasMissedSensitivities(void) const;

  private:
    // derivatives with respect to each parameter, at one state
    struct StateSensitivity {
      std::vector<Vector> disp;
      std::vector<double> lambda;
      double time;                    // of the domain in this state
    };
    void getSensitivityFromDomain(StateSensitivity &theState, int numGrads);

    int directionFromDomain(const Vector &deltaUhat, const Vector &phat);  // +1, -1, or 0: no step
    StaticIntegrator(const StaticIntegrator &);
    StaticIntegrator &operator=(const StaticIntegrator &);

    Vector *lastPathStep;             // displacements of the last accepted step, or 0
    int loadDirection;                // sign of the load increment of the last committed step

    StateSensitivity atStart, atEnd;  // of the step; empty if not known
    bool stepCommitted;               // since the last newStep
    double commitTime;                // time of the domain after it
    bool missedSensitivities;         // a step was committed without atEnd
    int sensitivityOf;                // parameter whose residual derivative is formed, or -1
};

#endif

