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
                                                                        
// $Revision: 1.10 $
// $Date: 2009-08-25 22:08:24 $
// $Source: /usr/local/cvs/OpenSees/SRC/analysis/integrator/IncrementalIntegrator.h,v $
                                                                        
#ifndef IncrementalIntegrator_h
#define IncrementalIntegrator_h

// Written: fmk 
// Created: Tue Sept 17 15:54:47: 1996
// Revision: A
//
// Description: This file contains the interface for IncrementalIntegrator. 
// IncrementalIntegrator is an algorithmic class for setting up the finite 
// element equations in an incremental analysis and for updating the nodal
// response quantities based on the values in the soln vector.
//
// What: "@(#) IncrementalIntegrator.h, revA"

#include <Integrator.h>

class LinearSOE;
class EigenSOE;
class AnalysisModel;
class ConvergenceTest;
class FE_Element;
class DOF_Group;
class Vector;

#define CURRENT_TANGENT 0
#define INITIAL_TANGENT 1
#define CURRENT_SECANT  2
#define INITIAL_THEN_CURRENT_TANGENT  3
#define NO_TANGENT  4
#define SECOND_TANGENT 5
#define HALL_TANGENT 6

class IncrementalIntegrator : public Integrator
{
  public:
    IncrementalIntegrator(int classTag);
    virtual ~IncrementalIntegrator();

    virtual void setLinks(AnalysisModel &theModel,
			  LinearSOE &theSOE,
			  ConvergenceTest *theTest);

    virtual void setEigenSOE(EigenSOE *theSOE);


    // methods to set up the system of equations
    virtual int  formTangent(int statusFlag = CURRENT_TANGENT);
    virtual int  formTangent(int statusFlag, 
			     double iFactor,
			     double cFactor);    
    virtual int  formUnbalance(void);

    // pure virtual methods to define the FE_ELe and DOF_Group contributions
    virtual int formEleTangent(FE_Element *theEle) =0;
    virtual int formNodTangent(DOF_Group *theDof) =0;    
    virtual int formEleResidual(FE_Element *theEle) =0;
    virtual int formNodUnbalance(DOF_Group *theDof) =0;    

    // methods to update the domain
    virtual int newStep(double deltaT);
    virtual int update(const Vector &deltaU) =0;
    virtual int commit(void);
    virtual int revertToLastStep(void);
    virtual int initialize(void);

    //    int setModalDampingFactors(const Vector &);
    int setupModal(const Vector *modalDampingValues);
    // adds fact times the modal damping forces to B
    int addModalDampingForce(const Vector *modalDampingValues, double fact = 1.0);
    int addModalDampingMatrix(const Vector *modalDampingValues);
    virtual double getCFactor(void);
    
    virtual const Vector &getVel(void);
    int doMv(const Vector &v, Vector &res);

    // the norm of the load that newStep() has already solved for, in the
    // integrators whose first increment comes from a solution (the predictor)
    virtual double getPredictorLoadNorm(int /*normType*/) const {return 0.0;}

    // dU . dP, with dU the step of the last update() and dP the change of the
    // loads in it: not zero in the integrators that change the load factor
    virtual double getLoadChangeWork(void) const {return 0.0;}

// AddingSensitivity:BEGIN //////////////////////////////////
    virtual int revertToStart();
    // true once after each return of the domain to its start: the analysis
    // then calls revertToStart() and sets up the model again
    bool domainRestarted(void);
    virtual int formIndependentSensitivityLHS(int statusFlag = CURRENT_TANGENT);
// AddingSensitivity:END ////////////////////////////////////
    
    // method introduced for domain decomposition
    virtual int getLastResponse(Vector &result, const ID &id);

    // The tangent's revision moves whenever the coefficients the integrator applies to the
    // element and nodal matrices in formTangent() change: a new time step size, or the next
    // sub-step of a scheme whose coefficients alternate (TRBDF2) or start differently
    // (Houbolt). An algorithm that factors its matrix once (-factorOnce, -initial) keeps
    // its factorization only while the revision it was formed at is still current.
    long long getTangentRevision(void) const;
    void setStepSize(double deltaT);     // called by an analysis before newStep(deltaT)
    void tangentCoefficientsChanged(void);

  protected:
    LinearSOE *getLinearSOE(void) const;
    AnalysisModel *getAnalysisModel(void) const;
    ConvergenceTest *getConvergenceTest(void) const;

    virtual int  formNodalUnbalance(void);        
    virtual int  formElementResidual(void);

    // the elements' part of the right-hand side of a sensitivity: formEleResidual() of the
    // integrator, for the FE_Elements that have an Element
    int addElementSensitivity(AnalysisModel &theModel, LinearSOE &theSystem);

    int statusFlag;
    double iFactor;
    double cFactor;

    //    Vector *modalDampingValues;
    EigenSOE *theEigenSOE;
    double *eigenVectors;
    Vector *eigenValues;
    Vector *dampingForces;
    bool isDiagonal;
    double *diagMass;
    Vector *mV;
    Vector *tmpV1;
    Vector *tmpV2;
    
  private:
    LinearSOE *theSOE;
    AnalysisModel *theAnalysisModel;
    ConvergenceTest *theTest;

    long long tangentRevision;         // 64-bit: a parameter study can move it every step
    double lastStepSize;
    int domainStartStamp;              // the domain's start stamp when last seen, -1 before
};

#endif

