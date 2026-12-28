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
class Domain;
class Node;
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

    virtual int commit(void);
    // the model is at its start: there is no step to go on from
    virtual int revertToStart(void);
    // take over the path that another integrator has followed
    void continuePath(const StaticIntegrator &previous);

    double getPredictorLoadNorm(int normType) const;
    double getLoadChangeWork(void) const {return loadChangeWork;}

  protected:
    // for getPredictorLoadNorm(), called in newStep()
    void setPredictorLoad(double dLambda, const Vector &phat);
    // for getLoadChangeWork(), called in update() with the step it makes
    void setLoadChange(double dLambda, const Vector &phat, const Vector &dU);

    // The load of a load factor of 1: what the unbalance changes by when the
    // factor grows by 1. The unbalance itself is not the same where the model
    // is not in balance, as after a reset under a constant load.
    void formReferenceLoad(Vector &phat);

    // For the integrators that follow a path: whether the first increment of a
    // step loads (+1) or unloads (-1). The displacements go on through a limit
    // point of the load, so the step goes to the side on which they continue
    // the last accepted step. Where the displacements themselves turn sharply,
    // as at the end of a snap-back, the determinant of the tangent knows
    // better: the load goes on as it did while its sign stays, and turns when
    // it changes together with the sign of phat^deltaUhat (at a bifurcation
    // the determinant alone changes).
    int commitPathStep(const Vector *deltaUstep);          // commit, and keep the step
    int pathDirection(const Vector &deltaUhat, const Vector &phat,
		      bool startFromDeterminant = false,   // without a step: beyond a peak it unloads
		      bool negative = false);              // the first step goes the other way
    // The equations are new, or the reference load is: the step is kept for the
    // dofs of the nodes, and as long as the load has the same direction.
    void startPath(const Vector &phat);
    bool hasPathStep(void) const;     // whether this integrator has made a step

    // The displacement of a dof of a node as a sum over the unknowns of the
    // equations: pairs of equation and factor, none if the dof is fixed. With
    // the transformation handler a tied dof has no equation of its own, and the
    // equations of its group are not in the order of the dofs of the node.
    typedef std::vector<std::pair<int, double> > EquationTerms;
    // "imposed": the dof also follows a dof without equation (a support, which
    // may have an imposed displacement) of the node it is tied to.
    static EquationTerms getTerms(Domain &theDomain, Node &theNode, int dof, bool &imposed);
    static double sumTerms(const EquationTerms &terms, const Vector &x);

    // Adds the derivative of the loads with respect to the active parameter to the
    // right-hand side, as LoadControl and Newmark do: the patterns put it on the
    // nodes, in place of the loads. They are to be put back after the last
    // parameter, with Domain::applyLoad(). With the load factor an unknown the
    // part that comes from its derivative is added for the constant patterns only.
    void addLoadSensitivity(AnalysisModel &theModel, LinearSOE &theSystem,
			    int grad, bool lambdaIsUnknown);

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

    StaticIntegrator(const StaticIntegrator &);
    StaticIntegrator &operator=(const StaticIntegrator &);

    struct PathStart {
      int direction;                  // of the load in the first increment of a step
      int determinant, work;          // signs at the start of it; 0 if not known
      PathStart(): direction(1), determinant(0), work(0) {}
    };
    PathStart lastStart, thisStart;   // of the last accepted step and of the present one
    std::vector<double> pathStep;     // displacements of the last accepted step; empty if there is none
    std::vector<double> pathLoad;     // the reference load
    Vector predictorLoad;             // the load of the first increment of this step
    double loadChangeWork;            // of the last update()
    std::vector<std::pair<int, int> > pathDOFs;  // node and dof of each equation; dof -1 for a multiplier
    bool ownPathStep;                 // pathStep was made by this integrator

    StateSensitivity atStart, atEnd;  // of the step; empty if not known
    bool stepCommitted;               // since the last newStep
    double commitTime;                // time of the domain after it
    bool missedSensitivities;         // a step was committed without atEnd
    int sensitivityOf;                // parameter whose residual derivative is formed, or -1
};

#endif

