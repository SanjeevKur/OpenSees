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

// The formulas are those of ForceBeamColumn2d/3d::computeReactions,
// computeSectionForces, computeReactionSensitivity and
// computeSectionForceSensitivity (see BeamElementLoads.h). The shear rows are
// multiplied by shearSign, which is exact; where the whole expression is a single
// product, the sign multiplies the load (shearSign*w)*t, so that a compiler
// contracting to FMA forms the same single rounding as forceBeamColumn's own w*t.

#include <BeamElementLoads.h>
#include <Vector.h>
#include <ID.h>
#include <ElementalLoad.h>
#include <SectionForceDeformation.h>
#include <classTags.h>

// the number of rows of sp to fill: the section's codes, never past sp
static int
numRows(const ID &code, const Vector &sp)
{
  int order = code.Size();
  if (sp.Size() < order)
    order = sp.Size();
  return order;
}

// the load types the 2d and 3d functions below apply; keep with their branches
bool
BeamElementLoads::supports2d(int type)
{
  return type == LOAD_TAG_Beam2dUniformLoad || type == LOAD_TAG_BeamUniformMoment ||
    type == LOAD_TAG_Beam2dPartialUniformLoad || type == LOAD_TAG_Beam2dPointLoad;
}

bool
BeamElementLoads::supports3d(int type)
{
  return type == LOAD_TAG_Beam3dUniformLoad || type == LOAD_TAG_Beam3dPartialUniformLoad ||
    type == LOAD_TAG_Beam3dPointLoad;
}

bool
BeamElementLoads::addBasicReactions2d(int type, const Vector &data, double loadFactor,
                                      double L, double *p0)
{
  if (type == LOAD_TAG_Beam2dUniformLoad) {
    double wa = data(1)*loadFactor;  // Axial
    double wy = data(0)*loadFactor;  // Transverse

    p0[0] -= wa*L;
    double V = 0.5*wy*L;
    p0[1] -= V;
    p0[2] -= V;
  }
  else if (type == LOAD_TAG_BeamUniformMoment) {
    double mz = data(2)*loadFactor;  // About z

    p0[1] += mz;
    p0[2] -= mz;
  }
  else if (type == LOAD_TAG_Beam2dPartialUniformLoad) {
    double waa = data(2)*loadFactor;  // Axial
    double wab = data(3)*loadFactor;  // Axial
    double wya = data(0)*loadFactor;  // Transverse
    double wyb = data(1)*loadFactor;  // Transverse
    double a = data(4)*L;
    double b = data(5)*L;

    p0[0] -= waa*(b-a) + 0.5*(wab-waa)*(b-a);
    double Fy = wya*(b-a);
    double c = a + 0.5*(b-a);
    p0[1] -= Fy*(1-c/L);
    p0[2] -= Fy*c/L;
    Fy = 0.5*(wyb-wya)*(b-a);
    c = a + 2.0/3.0*(b-a);
    p0[1] -= Fy*(1-c/L);
    p0[2] -= Fy*c/L;
  }
  else if (type == LOAD_TAG_Beam2dPointLoad) {
    double P = data(0)*loadFactor;
    double N = data(1)*loadFactor;
    double aOverL = data(2);

    if (aOverL < 0.0 || aOverL > 1.0)
      return true;   // a point load off the element has no effect on it

    double V1 = P*(1.0-aOverL);
    double V2 = P*aOverL;

    p0[0] -= N;
    p0[1] -= V1;
    p0[2] -= V2;
  }
  else
    return false;

  return true;
}

bool
BeamElementLoads::addSectionForces2d(int type, const Vector &data, double loadFactor,
                                     double L, double x, const ID &code, double shearSign,
                                     Vector &sp)
{
  int order = numRows(code, sp);

  if (type == LOAD_TAG_Beam2dUniformLoad) {
    double wa = data(1)*loadFactor;  // Axial
    double wy = data(0)*loadFactor;  // Transverse

    for (int ii = 0; ii < order; ii++) {
      switch(code(ii)) {
      case SECTION_RESPONSE_P:
        sp(ii) += wa*(L-x);
        break;
      case SECTION_RESPONSE_MZ:
        sp(ii) += wy*0.5*x*(x-L);
        break;
      case SECTION_RESPONSE_VY:
        // (shearSign*wy) is exact, so a compiler contracting to FMA forms
        // fma(+-wy, x-L/2, sp): the single rounding of forceBeamColumn's own expression
        sp(ii) += (shearSign*wy)*(x-0.5*L);
        break;
      default:
        break;
      }
    }
  }
  else if (type == LOAD_TAG_BeamUniformMoment) {
    double mz = data(2)*loadFactor;  // About z

    for (int ii = 0; ii < order; ii++) {
      switch(code(ii)) {
      case SECTION_RESPONSE_VY:
        sp(ii) += shearSign*mz;
        break;
      default:
        break;
      }
    }
  }
  else if (type == LOAD_TAG_Beam2dPartialUniformLoad) {
    double waa = data(2)*loadFactor;  // Axial
    double wab = data(3)*loadFactor;  // Axial
    double wya = data(0)*loadFactor;  // Transverse
    double wyb = data(1)*loadFactor;  // Transverse
    double a = data(4)*L;
    double b = data(5)*L;

    double Fa = waa*(b-a) + 0.5*(wab-waa)*(b-a); // resultant axial load
    double Fy = wya*(b-a); // resultant transverse load
    double c = a + 0.5*(b-a);
    double VI = Fy*(1-c/L);
    double VJ = Fy*c/L;
    Fy = 0.5*(wyb-wya)*(b-a); // resultant transverse load
    c = a + 2.0/3.0*(b-a);
    VI += Fy*(1-c/L);
    VJ += Fy*c/L;

    for (int ii = 0; ii < order; ii++) {
      if (x <= a) {
        switch(code(ii)) {
        case SECTION_RESPONSE_P:
          sp(ii) += Fa;
          break;
        case SECTION_RESPONSE_MZ:
          sp(ii) -= VI*x;
          break;
        case SECTION_RESPONSE_VY:
          sp(ii) -= shearSign*VI;
          break;
        default:
          break;
        }
      }
      else if (x >= b) {
        switch(code(ii)) {
        case SECTION_RESPONSE_MZ:
          sp(ii) += VJ*(x-L);
          break;
        case SECTION_RESPONSE_VY:
          sp(ii) += shearSign*VJ;
          break;
        default:
          break;
        }
      }
      else {
        double wx = wya + (wyb-wya)/(b-a)*(x-a);
        switch(code(ii)) {
        case SECTION_RESPONSE_P:
          sp(ii) += Fa - waa*(x-a) - 0.5*(wab-waa)/(b-a)*(x-a)*(x-a);
          break;
        case SECTION_RESPONSE_MZ:
          sp(ii) += -VI*x + wya*(x-a)*0.5*(x-a) + 0.5*(wx-wya)*(x-a)*(x-a)/3.0;
          break;
        case SECTION_RESPONSE_VY:
          sp(ii) += shearSign*(-VI + wya*(x-a) + 0.5*(wx-wya)*(x-a));
          break;
        default:
          break;
        }
      }
    }
  }
  else if (type == LOAD_TAG_Beam2dPointLoad) {
    double P = data(0)*loadFactor;
    double N = data(1)*loadFactor;
    double aOverL = data(2);

    if (aOverL < 0.0 || aOverL > 1.0)
      return true;   // a point load off the element has no effect on it

    double a = aOverL*L;

    double V1 = P*(1.0-aOverL);
    double V2 = P*aOverL;

    for (int ii = 0; ii < order; ii++) {
      if (x <= a) {
        switch(code(ii)) {
        case SECTION_RESPONSE_P:
          sp(ii) += N;
          break;
        case SECTION_RESPONSE_MZ:
          sp(ii) -= x*V1;
          break;
        case SECTION_RESPONSE_VY:
          sp(ii) -= shearSign*V1;
          break;
        default:
          break;
        }
      }
      else {
        switch(code(ii)) {
        case SECTION_RESPONSE_MZ:
          sp(ii) -= (L-x)*V2;
          break;
        case SECTION_RESPONSE_VY:
          sp(ii) += shearSign*V2;
          break;
        default:
          break;
        }
      }
    }
  }
  else
    return false;

  return true;
}

bool
BeamElementLoads::addBasicReactions3d(int type, const Vector &data, double loadFactor,
                                      double L, double *p0)
{
  if (type == LOAD_TAG_Beam3dUniformLoad) {
    double wy = data(0)*loadFactor;  // Transverse
    double wz = data(1)*loadFactor;  // Transverse
    double wa = data(2)*loadFactor;  // Axial

    p0[0] -= wa*L;
    double V = 0.5*wy*L;
    p0[1] -= V;
    p0[2] -= V;
    V = 0.5*wz*L;
    p0[3] -= V;
    p0[4] -= V;
  }
  else if (type == LOAD_TAG_Beam3dPartialUniformLoad) {
    double wy = data(0) * loadFactor;  // Transverse Y at start
    double wz = data(1) * loadFactor;  // Transverse Z at start
    double wa = data(2) * loadFactor;  // Axial at start
    double a = data(3) * L;
    double b = data(4) * L;
    double wyb = data(5) * loadFactor;  // Transverse Y at end
    double wzb = data(6) * loadFactor;  // Transverse Z at end
    double wab = data(7) * loadFactor;  // Axial at end
    p0[0] -= wa * (b - a) + 0.5 * (wab - wa) * (b - a);
    double c = a + 0.5 * (b - a);
    double Fy = wy * (b - a); // resultant transverse load Y (uniform part)
    p0[1] -= Fy * (1 - c / L);
    p0[2] -= Fy * c / L;
    double Fz = wz * (b - a); // resultant transverse load Z (uniform part)
    p0[3] -= Fz * (1 - c / L);
    p0[4] -= Fz * c / L;
    c = a + 2.0 / 3.0 * (b - a);
    Fy = 0.5 * (wyb - wy) * (b - a); // resultant transverse load Y (triang. part)
    p0[1] -= Fy * (1 - c / L);
    p0[2] -= Fy * c / L;
    Fz = 0.5 * (wzb - wz) * (b - a); // resultant transverse load Z (triang. part)
    p0[3] -= Fz * (1 - c / L);
    p0[4] -= Fz * c / L;
  }
  else if (type == LOAD_TAG_Beam3dPointLoad) {
    double Py = data(0)*loadFactor;
    double Pz = data(1)*loadFactor;
    double N  = data(2)*loadFactor;
    double aOverL = data(3);

    if (aOverL < 0.0 || aOverL > 1.0)
      return true;   // a point load off the element has no effect on it

    double V1 = Py*(1.0-aOverL);
    double V2 = Py*aOverL;
    p0[0] -= N;
    p0[1] -= V1;
    p0[2] -= V2;
    V1 = Pz*(1.0-aOverL);
    V2 = Pz*aOverL;
    p0[3] -= V1;
    p0[4] -= V2;
  }
  else
    return false;

  return true;
}

bool
BeamElementLoads::addSectionForces3d(int type, const Vector &data, double loadFactor,
                                     double L, double x, const ID &code, double shearSign,
                                     Vector &sp)
{
  int order = numRows(code, sp);

  if (type == LOAD_TAG_Beam3dUniformLoad) {
    double wy = data(0)*loadFactor;  // Transverse
    double wz = data(1)*loadFactor;  // Transverse
    double wa = data(2)*loadFactor;  // Axial

    for (int ii = 0; ii < order; ii++) {
      switch(code(ii)) {
      case SECTION_RESPONSE_P:
        sp(ii) += wa*(L-x);
        break;
      case SECTION_RESPONSE_MZ:
        sp(ii) += wy*0.5*x*(x-L);
        break;
      case SECTION_RESPONSE_VY:
        // one product with the sign on the load (see addSectionForces2d)
        sp(ii) += (shearSign*wy)*(x-0.5*L);
        break;
      case SECTION_RESPONSE_MY:
        sp(ii) += wz*0.5*x*(L-x);
        break;
      case SECTION_RESPONSE_VZ:
        sp(ii) += (shearSign*wz)*(0.5*L-x);
        break;
      default:
        break;
      }
    }
  }
  else if (type == LOAD_TAG_Beam3dPartialUniformLoad) {
    double wy = data(0) * loadFactor;  // Transverse Y at start
    double wz = data(1) * loadFactor;  // Transverse Z at start
    double wa = data(2) * loadFactor;  // Axial at start
    double a = data(3)*L;
    double b = data(4)*L;
    double wyb = data(5) * loadFactor;  // Transverse Y at end
    double wzb = data(6) * loadFactor;  // Transverse Z at end
    double wab = data(7) * loadFactor;  // Axial at end
    double Fa = wa * (b - a) + 0.5 * (wab - wa) * (b - a); // resultant axial load
    double Fy = wy * (b - a); // resultant transverse load
    double Fz = wz * (b - a); // resultant transverse load
    double c = a + 0.5 * (b - a);
    double VyI = Fy * (1 - c / L);
    double VyJ = Fy * c / L;
    double VzI = Fz * (1 - c / L);
    double VzJ = Fz * c / L;
    Fy = 0.5 * (wyb - wy) * (b - a); // resultant transverse load
    Fz = 0.5 * (wzb - wz) * (b - a); // resultant transverse load
    c = a + 2.0 / 3.0 * (b - a);
    VyI += Fy * (1 - c / L);
    VyJ += Fy * c / L;
    VzI += Fz * (1 - c / L);
    VzJ += Fz * c / L;

    for (int ii = 0; ii < order; ii++) {
      if (x <= a) {
        switch(code(ii)) {
        case SECTION_RESPONSE_P:
          sp(ii) += Fa;
          break;
        case SECTION_RESPONSE_MZ:
          sp(ii) -= VyI*x;
          break;
        case SECTION_RESPONSE_MY:
          sp(ii) += VzI*x;
          break;
        case SECTION_RESPONSE_VY:
          sp(ii) -= shearSign*VyI;
          break;
        case SECTION_RESPONSE_VZ:
          sp(ii) += shearSign*VzI;
          break;
        default:
          break;
        }
      }
      else if (x >= b) {
        switch(code(ii)) {
        case SECTION_RESPONSE_MZ:
          sp(ii) += VyJ*(x-L);
          break;
        case SECTION_RESPONSE_MY:
          sp(ii) -= VzJ*(x-L);
          break;
        case SECTION_RESPONSE_VY:
          sp(ii) += shearSign*VyJ;
          break;
        case SECTION_RESPONSE_VZ:
          sp(ii) -= shearSign*VzJ;
          break;
        default:
          break;
        }
      }
      else {
        double wyy = wy + (wyb - wy) / (b - a) * (x - a);
        double wzz = wz + (wzb - wz) / (b - a) * (x - a);
        switch(code(ii)) {
        case SECTION_RESPONSE_P:
          sp(ii) += Fa - wa * (x - a) - 0.5 * (wab - wa) / (b - a) * (x - a) * (x - a);
          break;
        case SECTION_RESPONSE_MZ:
          sp(ii) += -VyI * x + 0.5 * wy * (x - a) * (x - a) + 0.5 * (wyy - wy) * (x - a) * (x - a) / 3.0;
          break;
        case SECTION_RESPONSE_MY:
          sp(ii) += VzI * x - 0.5 * wz * (x - a) * (x - a) - 0.5 * (wzz - wz) * (x - a) * (x - a) / 3.0;
          break;
        case SECTION_RESPONSE_VY:
          sp(ii) += shearSign*(-VyI + wy * (x - a) + 0.5 * (wyy - wy) * (x - a));
          break;
        case SECTION_RESPONSE_VZ:
          // VZ = dMY/dx = VzI - wz (x-a) - 0.5 (wzz-wz) (x-a)
          sp(ii) -= shearSign*(-VzI + wz * (x - a) + 0.5 * (wzz - wz) * (x - a));
          break;
        default:
          break;
        }
      }
    }
  }
  else if (type == LOAD_TAG_Beam3dPointLoad) {
    double Py = data(0)*loadFactor;
    double Pz = data(1)*loadFactor;
    double N  = data(2)*loadFactor;
    double aOverL = data(3);

    if (aOverL < 0.0 || aOverL > 1.0)
      return true;   // a point load off the element has no effect on it

    double a = aOverL*L;

    double Vy1 = Py*(1.0-aOverL);
    double Vy2 = Py*aOverL;

    double Vz1 = Pz*(1.0-aOverL);
    double Vz2 = Pz*aOverL;

    for (int ii = 0; ii < order; ii++) {
      if (x <= a) {
        switch(code(ii)) {
        case SECTION_RESPONSE_P:
          sp(ii) += N;
          break;
        case SECTION_RESPONSE_MZ:
          sp(ii) -= x*Vy1;
          break;
        case SECTION_RESPONSE_VY:
          sp(ii) -= shearSign*Vy1;
          break;
        case SECTION_RESPONSE_MY:
          sp(ii) += x*Vz1;
          break;
        case SECTION_RESPONSE_VZ:
          sp(ii) += shearSign*Vz1;
          break;
        default:
          break;
        }
      }
      else {
        switch(code(ii)) {
        case SECTION_RESPONSE_MZ:
          sp(ii) -= (L-x)*Vy2;
          break;
        case SECTION_RESPONSE_VY:
          sp(ii) += shearSign*Vy2;
          break;
        case SECTION_RESPONSE_MY:
          sp(ii) += (L-x)*Vz2;
          break;
        case SECTION_RESPONSE_VZ:
          sp(ii) -= shearSign*Vz2;
          break;
        default:
          break;
        }
      }
    }
  }
  else
    return false;

  return true;
}

bool
BeamElementLoads::addBasicReactionSensitivity2d(int type, const Vector &data,
                                                ElementalLoad &load, int gradNumber,
                                                double L, double dLdh, double *dp0dh)
{
  if (type == LOAD_TAG_Beam2dUniformLoad) {
    double wy = data(0)*1.0;  // Transverse
    double wa = data(1)*1.0;  // Axial

    const Vector &sens = load.getSensitivityData(gradNumber);
    double dwydh = sens(0);
    double dwadh = sens(1);

    //p0[0] -= wa*L;
    dp0dh[0] -= wa*dLdh + dwadh*L;

    //double V = 0.5*wy*L;
    //p0[1] -= V;
    //p0[2] -= V;
    double dVdh = 0.5*(wy*dLdh + dwydh*L);
    dp0dh[1] -= dVdh;
    dp0dh[2] -= dVdh;
  }
  else if (type == LOAD_TAG_Beam2dPointLoad) {
    double P = data(0)*1.0;
    double aOverL = data(2);

    if (aOverL < 0.0 || aOverL > 1.0)
      return true;   // a point load off the element has no effect on it

    const Vector &sens = load.getSensitivityData(gradNumber);
    double dPdh = sens(0);
    double dNdh = sens(1);
    double daLdh = sens(2);

    //double V1 = P*(1.0-aOverL);
    //double V2 = P*aOverL;
    double dV1dh = P*(0.0-daLdh) + dPdh*(1.0-aOverL);
    double dV2dh = P*daLdh + dPdh*aOverL;

    //p0[0] -= N;
    //p0[1] -= V1;
    //p0[2] -= V2;
    dp0dh[0] -= dNdh;
    dp0dh[1] -= dV1dh;
    dp0dh[2] -= dV2dh;
  }
  else
    return false;

  return true;
}

bool
BeamElementLoads::addSectionForceSensitivity2d(int type, const Vector &data,
                                               ElementalLoad &load, int gradNumber,
                                               double L, double dLdh, double x, double dxdh,
                                               const ID &code, double shearSign,
                                               Vector &dspdh)
{
  int order = numRows(code, dspdh);

  if (type == LOAD_TAG_Beam2dUniformLoad) {
    double wy = data(0)*1.0;  // Transverse
    double wa = data(1)*1.0;  // Axial

    const Vector &sens = load.getSensitivityData(gradNumber);
    double dwydh = sens(0);
    double dwadh = sens(1);

    for (int ii = 0; ii < order; ii++) {
      switch(code(ii)) {
      case SECTION_RESPONSE_P:
        //sp(ii) += wa*(L-x);
        dspdh(ii) += dwadh*(L-x) + wa*(dLdh-dxdh);
        break;
      case SECTION_RESPONSE_MZ:
        //sp(ii) += wy*0.5*x*(x-L);
        dspdh(ii) += 0.5 * (dwydh*x*(x-L) + wy*(dxdh*(2*x-L)-x*dLdh));
        break;
      case SECTION_RESPONSE_VY:
        //sp(ii) += wy*(x-0.5*L);
        dspdh(ii) += shearSign*(dwydh*(x-0.5*L) + wy*(dxdh-0.5*dLdh));
        break;
      default:
        break;
      }
    }
  }
  else if (type == LOAD_TAG_Beam2dPartialUniformLoad) {
    // Needs to be done
    // Do nothing for now
  }
  else if (type == LOAD_TAG_Beam2dPointLoad) {
    double P = data(0)*1.0;
    double aOverL = data(2);

    if (aOverL < 0.0 || aOverL > 1.0)
      return true;   // a point load off the element has no effect on it

    const Vector &sens = load.getSensitivityData(gradNumber);
    double dPdh = sens(0);
    double dNdh = sens(1);
    double daLdh = sens(2);

    double a = aOverL*L;

    double V1 = P*(1.0-aOverL);
    double V2 = P*aOverL;
    double dV1dh = P*(0.0-daLdh) + dPdh*(1.0-aOverL);
    double dV2dh = P*daLdh + dPdh*aOverL;

    for (int ii = 0; ii < order; ii++) {
      if (x <= a) {
        switch(code(ii)) {
        case SECTION_RESPONSE_P:
          //sp(ii) += N;
          dspdh(ii) += dNdh;
          break;
        case SECTION_RESPONSE_MZ:
          //sp(ii) -= x*V1;
          dspdh(ii) -= (dxdh*V1 + x*dV1dh);
          break;
        case SECTION_RESPONSE_VY:
          //sp(ii) -= V1;
          dspdh(ii) -= shearSign*dV1dh;
          break;
        default:
          break;
        }
      }
      else {
        switch(code(ii)) {
        case SECTION_RESPONSE_MZ:
          //sp(ii) -= (L-x)*V2;
          dspdh(ii) -= (dLdh-dxdh)*V2 + (L-x)*dV2dh;
          break;
        case SECTION_RESPONSE_VY:
          //sp(ii) += V2;
          dspdh(ii) += shearSign*dV2dh;
          break;
        default:
          break;
        }
      }
    }
  }
  else
    return false;

  return true;
}

bool
BeamElementLoads::addBasicReactionSensitivity3d(int type, const Vector &data,
                                                ElementalLoad &load, int gradNumber,
                                                double L, double dLdh, double *dp0dh)
{
  if (type == LOAD_TAG_Beam3dUniformLoad) {
    double wy = data(0)*1.0;  // Transverse
    double wz = data(1)*1.0;  // Transverse
    double wa = data(2)*1.0;  // Axial

    const Vector &sens = load.getSensitivityData(gradNumber);
    double dwydh = sens(0);
    double dwzdh = sens(1);
    double dwadh = sens(2);

    //p0[0] -= wa*L;
    dp0dh[0] -= wa*dLdh + dwadh*L;

    //double V = 0.5*wy*L;
    //p0[1] -= V;
    //p0[2] -= V;
    double dVdh = 0.5*(wy*dLdh + dwydh*L);
    dp0dh[1] -= dVdh;
    dp0dh[2] -= dVdh;
    //V = 0.5*wz*L;
    dVdh = 0.5*(wz*dLdh + dwzdh*L);
    dp0dh[3] -= dVdh;
    dp0dh[4] -= dVdh;
  }
  else if (type == LOAD_TAG_Beam3dPointLoad) {
    double Py = data(0)*1.0;
    double Pz = data(1)*1.0;
    double aOverL = data(3);

    if (aOverL < 0.0 || aOverL > 1.0)
      return true;   // a point load off the element has no effect on it

    const Vector &sens = load.getSensitivityData(gradNumber);
    double dPydh = sens(0);
    double dPzdh = sens(1);
    double dNdh  = sens(2);
    double daLdh = sens(3);

    //double V1 = Py*(1.0-aOverL);
    //double V2 = Py*aOverL;
    double dV1dh = Py*(0.0-daLdh) + dPydh*(1.0-aOverL);
    double dV2dh = Py*daLdh + dPydh*aOverL;

    //p0[0] -= N;
    //p0[1] -= V1;
    //p0[2] -= V2;
    dp0dh[0] -= dNdh;
    dp0dh[1] -= dV1dh;
    dp0dh[2] -= dV2dh;

    dV1dh = Pz*(0.0-daLdh) + dPzdh*(1.0-aOverL);
    dV2dh = Pz*daLdh + dPzdh*aOverL;
    dp0dh[3] -= dV1dh;
    dp0dh[4] -= dV2dh;
  }
  else
    return false;

  return true;
}

bool
BeamElementLoads::addSectionForceSensitivity3d(int type, const Vector &data,
                                               ElementalLoad &load, int gradNumber,
                                               double L, double dLdh, double x, double dxdh,
                                               const ID &code, double shearSign,
                                               Vector &dspdh)
{
  int order = numRows(code, dspdh);

  if (type == LOAD_TAG_Beam3dUniformLoad) {
    double wy = data(0)*1.0;  // Transverse
    double wz = data(1)*1.0;  // Transverse
    double wa = data(2)*1.0;  // Axial

    const Vector &sens = load.getSensitivityData(gradNumber);
    double dwydh = sens(0);
    double dwzdh = sens(1);
    double dwadh = sens(2);

    for (int ii = 0; ii < order; ii++) {
      switch(code(ii)) {
      case SECTION_RESPONSE_P:
        //sp(ii) += wa*(L-x);
        dspdh(ii) += dwadh*(L-x) + wa*(dLdh-dxdh);
        break;
      case SECTION_RESPONSE_MZ:
        //sp(ii) += wy*0.5*x*(x-L);
        dspdh(ii) += 0.5*(dwydh*x*(x-L) + wy*(dxdh*(2*x-L)-x*dLdh));
        break;
      case SECTION_RESPONSE_VY:
        //sp(ii) += wy*(x-0.5*L);
        dspdh(ii) += shearSign*(dwydh*(x-0.5*L) + wy*(dxdh-0.5*dLdh));
        break;
      case SECTION_RESPONSE_MY:
        //sp(ii) += wz*0.5*x*(L-x);
        dspdh(ii) += 0.5*(dwzdh*x*(L-x) + wz*(dxdh*(L-2*x) + x*dLdh));
        break;
      case SECTION_RESPONSE_VZ:
        //sp(ii) += wz*(0.5*L-x);
        dspdh(ii) += shearSign*(dwzdh*(0.5*L-x) + wz*(0.5*dLdh-dxdh));
        break;
      default:
        break;
      }
    }
  }
  else if (type == LOAD_TAG_Beam3dPointLoad) {
    double Py = data(0)*1.0;
    double Pz = data(1)*1.0;
    double aOverL = data(3);

    if (aOverL < 0.0 || aOverL > 1.0)
      return true;   // a point load off the element has no effect on it

    const Vector &sens = load.getSensitivityData(gradNumber);
    double dPydh = sens(0);
    double dPzdh = sens(1);
    double dNdh = sens(2);
    double daLdh = sens(3);

    double a = aOverL*L;

    double Vy1 = Py*(1.0-aOverL);
    double Vy2 = Py*aOverL;
    double dVy1dh = Py*(0.0-daLdh) + dPydh*(1.0-aOverL);
    double dVy2dh = Py*daLdh + dPydh*aOverL;

    double Vz1 = Pz*(1.0 - aOverL);
    double Vz2 = Pz*aOverL;
    double dVz1dh = Pz*(0.0 - daLdh) + dPzdh*(1.0 - aOverL);
    double dVz2dh = Pz*daLdh + dPzdh*aOverL;

    for (int ii = 0; ii < order; ii++) {
      if (x <= a) {
        switch(code(ii)) {
        case SECTION_RESPONSE_P:
          //sp(ii) += N;
          dspdh(ii) += dNdh;
          break;
        case SECTION_RESPONSE_MZ:
          //sp(ii) -= x*Vy1;
          dspdh(ii) -= (dxdh*Vy1 + x*dVy1dh);
          break;
        case SECTION_RESPONSE_VY:
          //sp(ii) -= Vy1;
          dspdh(ii) -= shearSign*dVy1dh;
          break;
        case SECTION_RESPONSE_MY:
          //sp(ii) += x*Vz1;
          dspdh(ii) += (dxdh*Vz1 + x*dVz1dh);
          break;
        case SECTION_RESPONSE_VZ:
          //sp(ii) += Vz1;
          dspdh(ii) += shearSign*dVz1dh;
          break;
        default:
          break;
        }
      }
      else {
        switch(code(ii)) {
        case SECTION_RESPONSE_MZ:
          //sp(ii) -= (L-x)*Vy2;
          dspdh(ii) -= (dLdh-dxdh)*Vy2 + (L-x)*dVy2dh;
          break;
        case SECTION_RESPONSE_VY:
          //sp(ii) += Vy2;
          dspdh(ii) += shearSign*dVy2dh;
          break;
        case SECTION_RESPONSE_MY:
          //sp(ii) += (L-x)*Vz2;
          dspdh(ii) += (dLdh-dxdh)*Vz2 + (L-x)*dVz2dh;
          break;
        case SECTION_RESPONSE_VZ:
          //sp(ii) -= Vz2;
          dspdh(ii) -= shearSign*dVz2dh;
          break;
        default:
          break;
        }
      }
    }
  }
  else
    return false;

  return true;
}
