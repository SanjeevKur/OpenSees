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

// Equilibrium of a straight beam under its element loads, shared by the
// beam-column elements that interpolate forces (forceBeamColumn, its CBDI
// variant, mixedBeamColumn), so that every element supports the same load
// types with the same formulas.
//
// For one element load, these functions add
//   - the reactions of the simply supported basic system, p0:
//       2d {N, V1, V2}, 3d {N, Vy1, Vy2, Vz1, Vz2};
//   - the section forces sp at a section at distance x from node I, in the
//     order of the section's response codes code (P, MZ, VY, MY, VZ); rows
//     with other codes are left unchanged.
//
// shearSign states the element's shear convention, which the load's shear
// must follow to be in equilibrium with the element's own section forces:
// +1 when the element's shear is V = +dM/dx (forceBeamColumn: VY = (q1+q2)/L),
// -1 when it is V = -dM/dx (CBDI: VY = -wp N - (q1+q2)/L).
//
// The functions return true when the load type is a beam load of that
// dimension handled here (a point load off the element adds nothing),
// false otherwise.
//
// The ...Sensitivity functions add the derivatives of p0 and sp with respect
// to the parameter gradNumber (DDM), given the derivatives dL/dh of the length
// and dx/dh of the section location; data is the load's getData(type, 1.0).
// Some loads return the same static Vector from getData and getSensitivityData
// (Beam2dUniformLoad, Beam2dPointLoad), so these functions read all of data
// before they call load.getSensitivityData; keep that order.

#ifndef BeamElementLoads_h
#define BeamElementLoads_h

class Vector;
class ID;
class ElementalLoad;

namespace BeamElementLoads {

  // Whether the functions below apply load type type (the type getData
  // returns): an element that keeps its loads to evaluate later asks this
  // when a load is added, so that it can refuse one it could not apply.
  bool supports2d(int type);
  bool supports3d(int type);

  // 2d: Beam2dUniformLoad, BeamUniformMoment, Beam2dPartialUniformLoad, Beam2dPointLoad
  bool addBasicReactions2d(int type, const Vector &data, double loadFactor,
                           double L, double *p0);
  bool addSectionForces2d(int type, const Vector &data, double loadFactor,
                          double L, double x, const ID &code, double shearSign,
                          Vector &sp);

  // 3d: Beam3dUniformLoad, Beam3dPartialUniformLoad, Beam3dPointLoad
  bool addBasicReactions3d(int type, const Vector &data, double loadFactor,
                           double L, double *p0);
  bool addSectionForces3d(int type, const Vector &data, double loadFactor,
                          double L, double x, const ID &code, double shearSign,
                          Vector &sp);

  // 2d: Beam2dUniformLoad, Beam2dPointLoad; for Beam2dPartialUniformLoad the
  // section force derivative is not implemented and adds nothing
  bool addBasicReactionSensitivity2d(int type, const Vector &data,
                                     ElementalLoad &load, int gradNumber,
                                     double L, double dLdh, double *dp0dh);
  bool addSectionForceSensitivity2d(int type, const Vector &data,
                                    ElementalLoad &load, int gradNumber,
                                    double L, double dLdh, double x, double dxdh,
                                    const ID &code, double shearSign,
                                    Vector &dspdh);

  // 3d: Beam3dUniformLoad, Beam3dPointLoad
  bool addBasicReactionSensitivity3d(int type, const Vector &data,
                                     ElementalLoad &load, int gradNumber,
                                     double L, double dLdh, double *dp0dh);
  bool addSectionForceSensitivity3d(int type, const Vector &data,
                                    ElementalLoad &load, int gradNumber,
                                    double L, double dLdh, double x, double dxdh,
                                    const ID &code, double shearSign,
                                    Vector &dspdh);
}

#endif
