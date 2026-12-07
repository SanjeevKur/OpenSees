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
                                                                        
// $Revision: 1.7 $
// $Date: 2010-02-04 19:16:19 $
// $Source: /usr/local/cvs/OpenSees/SRC/element/ElementalLoad.h,v $
                                                                        
                                                                        
#ifndef ElementalLoad_h
#define ElementalLoad_h

// Written: fmk 
//
// Purpose: This file contains the class definition for ElementalLoad.
// ElementalLoad is an abstract class.

#include <Load.h>
#include <Vector.h>

class Element;

class ElementalLoad : public Load
{
  public:
    ElementalLoad(int tag, int classTag, int eleTag);
    ElementalLoad(int tag, int classTag);
    ElementalLoad(int classTag);    
    ~ElementalLoad();

    virtual void setDomain(Domain *theDomain);
    virtual int applyLoad(double loadfactor);
    virtual int applyLoad(const Vector &loadfactors);
    virtual const Vector &getData(int &type, double loadFactor) = 0;
    virtual const Vector &getSensitivityData(int gradIndex);

    // the type getData reports (the LOAD_TAG an element dispatches on), without
    // getData's side effects: the class tag, except where a subclass reports
    // another type (the node-based thermal actions)
    virtual int getLoadType(void) const;

    // whether theEle applies this load: the one question asked when the load is
    // defined (Domain::addElementalLoad) and before it is applied (applyLoad).
    // loadFactorVector: the load's pattern applies it with a vector of load
    // factors (LoadPattern::appliesLoadFactorVector), so applyLoad(const Vector &)
    // is the path. The base load asks the list of the element's addLoad that
    // path reaches (Element::canTakeLoad or Element::canTakeLoadFactors).
    virtual bool isTakenBy(const Element &theEle, bool loadFactorVector) const;

    virtual int getElementTag(void);

  protected:
    int eleTag;
    Element *theElement;  // pointer to associated element

  private:

};

#endif

