/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
**                                                                    **
** (C) Copyright 1999, The Regents of the University of California    **
** All Rights Reserved.                                               **
**                                                                    **
** Commercial use of this program without express permission of the  **
** University of California, Berkeley, is strictly prohibited.  See   **
** file 'COPYRIGHT'  in main directory for information on usage and   **
** redistribution,  and for a DISCLAIMER OF ALL WARRANTIES.           **
**                                                                    **
** ****************************************************************** */

#ifndef ElementResponseCheck_h
#define ElementResponseCheck_h

// An element recorder given a list of elements asks each for its response
// once, when it is initialised. An element that does not exist, or that does
// not know the response asked of it (a misspelt word, a section number past
// the element's last section), has no columns, and the columns of the others
// move up. This was done without a word; the recorder now names them, once.

#include <OPS_Globals.h>
#include <Domain.h>
#include <Element.h>
#include <ID.h>
#include <Response.h>

inline void
warnElementsWithoutResponse(const char *recorderName, const ID &eleTags,
			    Response **theResponses, Domain &theDomain,
			    const char **responseArgs, int numArgs)
{
  int numMissing = 0, numSilent = 0;
  for (int i = 0; i < eleTags.Size(); i++) {
    if (theResponses[i] != 0)
      continue;
    if (theDomain.getElement(eleTags(i)) == 0)
      numMissing++;
    else
      numSilent++;
  }
  if (numMissing == 0 && numSilent == 0)
    return;

  opserr << "WARNING recorder " << recorderName << ":";
  if (numMissing != 0) {
    opserr << " element(s) not found:";
    for (int i = 0; i < eleTags.Size(); i++)
      if (theResponses[i] == 0 && theDomain.getElement(eleTags(i)) == 0)
	opserr << " " << eleTags(i);
    opserr << ";";
  }
  if (numSilent != 0) {
    opserr << " element(s) giving no response to '";
    for (int j = 0; j < numArgs; j++)
      opserr << (j > 0 ? " " : "") << responseArgs[j];
    opserr << "':";
    for (int i = 0; i < eleTags.Size(); i++)
      if (theResponses[i] == 0 && theDomain.getElement(eleTags(i)) != 0)
	opserr << " " << eleTags(i);
    opserr << ";";
  }
  opserr << " they have no columns, and the columns of the others move up" << endln;
}

#endif
