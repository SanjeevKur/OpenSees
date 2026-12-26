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
#include <OPS_Globals.h>
#include <ID.h>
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

// When the element has failed to find compatible forces and deformations:
// which section is most out of balance (in the same weighed norm), where it
// is, and how much of its initial stiffness it has left in its weakest
// component. A section with (almost) none left, as a perfectly plastic
// material on its plateau, cannot be followed by a force-based element,
// whose sections must take any force the element asks of them; a small
// hardening, or a displacement-based element, carries the analysis on.
inline void
forceBeamColumnReportSectionBalance(const char *eleType, int eleTag,
                                    SectionForceDeformation **sections, int numSections,
                                    const Vector *Ss, const Vector *Ssr, const double *xi)
{
  int worst = -1;
  double rmax = -1.0;
  for (int i = 0; i < numSections; i++) {
    const Matrix &fs0 = sections[i]->getInitialFlexibility();
    int n = Ss[i].Size();
    if (Ssr[i].Size() != n)
      continue;
    double r = 0.0;
    for (int a = 0; a < n; a++)
      for (int b = 0; b < n; b++)
	r += (Ss[i](a) - Ssr[i](a))*fs0(a,b)*(Ss[i](b) - Ssr[i](b));
    // a section whose imbalance is not even a number is the worst
    if (worst < 0 || !(r <= rmax)) {
      rmax = r;
      worst = i;
      if (r != r)
	break;
    }
  }
  if (worst < 0)
    return;

  // copies: a section may give both tangents through one matrix
  Matrix ks(sections[worst]->getSectionTangent());
  Matrix ks0(sections[worst]->getInitialTangent());
  const ID &code = sections[worst]->getType();
  int n = ks.noRows();
  int weakest = -1;
  double ratio = 0.0;
  for (int a = 0; a < n && a < ks0.noRows(); a++) {
    if (ks0(a,a) == 0.0)
      continue;
    double r = ks(a,a)/ks0(a,a);
    if (weakest < 0 || r < ratio) {
      ratio = r;
      weakest = a;
    }
  }

  opserr << "WARNING - " << eleType << " " << eleTag << ": section " << worst + 1
	 << " of " << numSections;
  if (xi != 0)
    opserr << " (x/L = " << xi[worst] << ")";
  opserr << " does not give the forces the element asks of it";
  if (weakest >= 0) {
    const char *name = "";
    switch (weakest < code.Size() ? code(weakest) : -1) {
    case SECTION_RESPONSE_P:  name = "axial (P) "; break;
    case SECTION_RESPONSE_MZ: name = "bending (Mz) "; break;
    case SECTION_RESPONSE_MY: name = "bending (My) "; break;
    case SECTION_RESPONSE_VY: name = "shear (Vy) "; break;
    case SECTION_RESPONSE_VZ: name = "shear (Vz) "; break;
    case SECTION_RESPONSE_T:  name = "torsional (T) "; break;
    default: break;
    }
    opserr << "; its " << name << "stiffness is " << ratio << " of its initial";
    if (ratio < 1.0e-2)
      opserr << ": the section has no stiffness left. A force-based element cannot follow a section"
	     << " on a plateau (a perfectly plastic material); a small hardening of the material, or"
	     << " a displacement-based element (dispBeamColumn), carries the analysis on";
  }
  opserr << "\n";
}

#endif
