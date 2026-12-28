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
                                                                        
// $Revision: 1.6 $
// $Date: 2003-03-06 20:32:01 $
// $Source: /usr/local/cvs/OpenSees/SRC/analysis/integrator/TransientIntegrator.h,v $
                                                                        
                                                                        
// File: ~/analysis/integrator/TransientIntegrator.h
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
// What: "@(#) TransientIntegrator.h, revA"

#ifndef TransientIntegrator_h
#define TransientIntegrator_h

#include <IncrementalIntegrator.h>
#include <vector>
class Information;
class LinearSOE;
class AnalysisModel;
class FE_Element;
class DOF_Group;
class Vector;

class TransientIntegrator : public IncrementalIntegrator
{
  public:
    TransientIntegrator(int classTag);
    virtual ~TransientIntegrator();

    virtual int formTangent(int statFlag);
    virtual int formTangent(int statusFlag, 
			    double iFactor,
			    double cFactor);    

    virtual int formUnbalance(void);
    virtual int formEleResidual(FE_Element *theEle);
    virtual int formNodUnbalance(DOF_Group *theDof);    

    virtual const Vector& getVel(void) = 0; // For modal damping
    
    virtual int initialize(void) {return 0;};
    virtual int revertToStart(void);

  protected:
    // For the schemes that need the response of earlier steps: whether the dofs
    // have other equations than at the last call, so that vectors kept from
    // earlier steps no longer fit. True at the first call and after a restart.
    bool equationsChanged(void);

    // the unbalance at the end of a step that a _TP kind keeps for the next one
    int formUnbalanceToKeep(double modalFactor);
    
  private:
    std::vector<int> theEquations; // node, number of dofs and equations of each group
};

#endif

