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

// Section equilibrium check of the force-based beam-column elements.
//
// The elements accepted an iteration when the energy norm dW = dv . dSe fell
// below tol. A later attempt of their state determination (initial flexibility
// iterations after regular Newton diverged) can reach a tiny dW while a section
// still does not give the forces the element asks of it: the element then
// reports end forces its sections cannot carry. An iteration is converged only
// when, in addition, every section is in balance:
//
//   max_i sqrt(r_i' fs0_i r_i) <= relTol * max_i sqrt(max(Ss_i' fs0_i Ss_i, Ssr_i' fs0_i Ssr_i))
//
// with r_i = Ss_i - Ssr_i (section forces asked by the element minus those
// the section gives) and fs0_i the section's initial flexibility, which weighs
// axial force, moments and torsion consistently. A residual whose energy
// r_i' fs0_i r_i is below the element's own tolerance tol is accepted as well
// (an unloaded element has forces of rounding size only).

#ifndef ForceBeamColumnSectionBalance_h
#define ForceBeamColumnSectionBalance_h

#include <SectionForceDeformation.h>
#include <Vector.h>
#include <Matrix.h>
#include <math.h>

inline bool
forceBeamColumnSectionsBalanced(SectionForceDeformation **sections, int numSections,
                                const Vector *Ss, const Vector *Ssr, double tol,
                                double relTol = 1.0e-6)
{
  double rmax = 0.0;
  double smax = 0.0;
  for (int i = 0; i < numSections; i++) {
    const Matrix &fs0 = sections[i]->getInitialFlexibility();
    int n = Ss[i].Size();
    double r = 0.0, s = 0.0, sr = 0.0;
    for (int a = 0; a < n; a++) {
      double ra = Ss[i](a) - Ssr[i](a);
      for (int b = 0; b < n; b++) {
        double f = fs0(a,b);
        r += ra*f*(Ss[i](b) - Ssr[i](b));
        s += Ss[i](a)*f*Ss[i](b);
        sr += Ssr[i](a)*f*Ssr[i](b);
      }
    }
    if (r > rmax)
      rmax = r;
    if (s > smax)
      smax = s;
    if (sr > smax)
      smax = sr;
  }
  if (rmax <= tol)
    return true;
  return sqrt(rmax) <= relTol*sqrt(smax);
}

#endif
