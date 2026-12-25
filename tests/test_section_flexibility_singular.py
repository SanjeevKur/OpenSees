try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import math

import pytest

# When every fibre of a section has yielded (elastic-perfectly-plastic fibres),
# the section stiffness is singular. SectionForceDeformation::
# getSectionFlexibility then returned what a failed Matrix::Invert leaves (the
# partly factored stiffness, here zero), and mixedBeamColumn inverted the
# tangent the same way: a zero flexibility makes the section rigid, so a
# force-based element converged with end forces the section could not carry.
# A cantilever loaded past its plastic moment was accepted with the element
# reporting the applied moment (up to 1.67 times the section's 240000).
#
# The checks use the closed-form plastic moment of the rectangle, Mp =
# fy w h^2 / 4 (60 fibres over the depth reproduce it exactly), and with an
# axial force N = 0.5 Np, Mp (1 - (N/Np)^2): past the limit no accepted step
# may report a larger end moment, and every accepted step's end moment equals
# its end section's moment; below the limit every step is accepted; with 1 %
# hardening the response past the limit is accepted, consistent as before.

E, FY, L, H = 200.0, 0.25, 3000.0, 400.0
MP0 = 240000.0
W = MP0 * 4 / (FY * H * H)
NP = FY * W * H


def _cantilever(element, ndm, fac, b=0.0, axial=0.0, steps=20):
   ops.wipe()
   ops.model('basic', '-ndm', ndm, '-ndf', 3 if ndm == 2 else 6)
   if b:
      ops.uniaxialMaterial('Steel01', 1, FY, E, b)
   else:
      ops.uniaxialMaterial('ElasticPP', 1, E, FY / E)
   if ndm == 2:
      ops.node(1, 0.0, 0.0)
      ops.node(2, L, 0.0)
      ops.fix(1, 1, 1, 1)
      ops.section('Fiber', 1)
      ops.patch('rect', 1, 60, 1, -H / 2, -W / 2, H / 2, W / 2)
      ops.geomTransf('Linear', 1)
   else:
      ops.node(1, 0.0, 0.0, 0.0)
      ops.node(2, L, 0.0, 0.0)
      ops.fix(1, 1, 1, 1, 1, 1, 1)
      ops.section('Fiber', 1, '-GJ', 1.0e12)
      ops.patch('rect', 1, 60, 4, -H / 2, -W / 2, H / 2, W / 2)
      ops.geomTransf('Linear', 1, 0.0, 0.0, 1.0)
   ops.beamIntegration('Lobatto', 1, 1, 5)
   ops.element(element, 1, 1, 2, 1, 1)
   ops.constraints('Plain')
   ops.numberer('RCM')
   ops.system('BandGeneral')
   ops.test('NormDispIncr', 1e-8, 50, 0)
   ops.algorithm('Newton')
   limit = MP0
   if axial:
      ops.timeSeries('Constant', 1)
      ops.pattern('Plain', 1, 1)
      if ndm == 2:
         ops.load(2, -axial * NP, 0.0, 0.0)
      else:
         ops.load(2, -axial * NP, 0.0, 0.0, 0.0, 0.0, 0.0)
      ops.integrator('LoadControl', 1.0)
      ops.analysis('Static')
      assert ops.analyze(1) == 0
      ops.loadConst('-time', 0.0)
      limit = MP0 * (1 - axial ** 2)
   ops.timeSeries('Linear', 2)
   ops.pattern('Plain', 2, 2)
   if ndm == 2:
      ops.load(2, 0.0, 1.0, 0.0)
   else:
      ops.load(2, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0)
   ops.integrator('LoadControl', fac * limit / L / steps)
   ops.analysis('Static')
   out = []
   for i in range(steps):
      if ops.analyze(1) != 0:
         break
      f = ops.eleForce(1)
      m_ele = abs(f[2]) if ndm == 2 else abs(f[5])
      s = ops.eleResponse(1, 'section', 1, 'force')
      m_sec = abs(s[1])
      out.append((m_ele, m_sec))
   ops.wipe()
   return limit, out


ELEMENTS = [('forceBeamColumn', 2), ('forceBeamColumn', 3), ('mixedBeamColumn', 2), ('mixedBeamColumn', 3)]


@pytest.mark.parametrize('fac', [1.01, 1.667])
@pytest.mark.parametrize('axial', [0.0, 0.5])
@pytest.mark.parametrize('element,ndm', ELEMENTS)
def test_no_moment_above_the_plastic_limit(element, ndm, axial, fac):
   limit, out = _cantilever(element, ndm, fac, axial=axial)
   for step, (m_ele, m_sec) in enumerate(out):
      assert m_ele <= limit * (1 + 1e-6), (step, m_ele, limit)
      assert abs(m_ele - m_sec) <= 1e-6 * limit, (step, m_ele, m_sec)


@pytest.mark.parametrize('element,ndm', ELEMENTS)
def test_below_the_limit_every_step_is_accepted(element, ndm):
   limit, out = _cantilever(element, ndm, 0.98)
   assert len(out) == 20
   for step, (m_ele, m_sec) in enumerate(out):
      assert abs(m_ele - m_sec) <= 1e-6 * limit, (step, m_ele, m_sec)
   assert math.isclose(out[-1][0], 0.98 * limit, rel_tol=1e-9)


# Biaxial bending of a square fibre section: the fibres near the neutral axis
# stay elastic, so the section stiffness is small but not singular, and a
# later attempt of the element's state determination (initial-flexibility
# iterations after regular Newton diverged) reached a tiny energy norm with
# the base section out of balance: the element reported up to 1.25 times the
# moment its section could carry. The limit for a moment in direction e is the
# section's own plastic capacity, fy A sum |e_y z_i - e_z y_i| over the fibres
# (limit analysis, independent of OpenSees).

A_SQ = (4 * MP0 / FY) ** (1 / 3)


def _biaxial(angle_deg, element='forceBeamColumn', n=30, fac=1.667, steps=20):
   ops.wipe()
   ops.model('basic', '-ndm', 3, '-ndf', 6)
   ops.node(1, 0.0, 0.0, 0.0)
   ops.node(2, L, 0.0, 0.0)
   ops.fix(1, 1, 1, 1, 1, 1, 1)
   ops.uniaxialMaterial('ElasticPP', 1, E, FY / E)
   ops.section('Fiber', 1, '-GJ', 1.0e12)
   ops.patch('rect', 1, n, n, -A_SQ / 2, -A_SQ / 2, A_SQ / 2, A_SQ / 2)
   ops.geomTransf('Linear', 1, 0.0, 0.0, 1.0)
   ops.beamIntegration('Lobatto', 1, 1, 5)
   ops.element(element, 1, 1, 2, 1, 1)
   a = math.radians(angle_deg)
   py, pz = math.cos(a), -math.sin(a)          # tip load direction in the section plane
   # the base moment of a tip load (0, py, pz) at distance L: My = -pz L, Mz = py L
   ey, ez = -pz, py                            # unit moment direction (My, Mz)
   h = A_SQ / n
   cells = [(-A_SQ / 2 + (i + 0.5) * h, -A_SQ / 2 + (j + 0.5) * h) for i in range(n) for j in range(n)]
   limit = sum(FY * h * h * abs(ey * z - ez * y) for y, z in cells)   # max of e . M, M = (sum s z A, -sum s y A)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.load(2, 0.0, py, pz, 0.0, 0.0, 0.0)
   ops.constraints('Plain')
   ops.numberer('RCM')
   ops.system('BandGeneral')
   ops.test('NormUnbalance', 1e-6, 50, 0)
   ops.algorithm('Newton')
   ops.integrator('LoadControl', fac * limit / L / steps)
   ops.analysis('Static')
   out = []
   for i in range(steps):
      if ops.analyze(1) != 0:
         break
      f = ops.eleForce(1)
      q = ops.eleResponse(1, 'basicForces')        # N, Mz1, Mz2, My1, My2, T
      s = ops.eleResponse(1, 'section', 1, 'force')  # N, Mz, My, T at the base
      out.append((math.hypot(f[4], f[5]), q[1], q[3], s[1], s[2]))
   ops.wipe()
   return limit, out


@pytest.mark.parametrize('angle', [10.0, 22.5, 45.0])
def test_biaxial_no_moment_above_the_section_capacity(angle):
   limit, out = _biaxial(angle)
   assert out
   for step, (m_ele, mz1, my1, s_mz, s_my) in enumerate(out):
      assert m_ele <= limit * (1 + 1e-6), (step, m_ele, limit)
      # the base section (xi = 0) gives Mz = -Mz1, My = -My1
      assert abs(s_mz + mz1) <= 1e-6 * limit and abs(s_my + my1) <= 1e-6 * limit, (step, mz1, s_mz, my1, s_my)


@pytest.mark.parametrize('element,ndm', ELEMENTS)
def test_hardening_section_past_the_limit_is_accepted(element, ndm):
   limit, out = _cantilever(element, ndm, 1.3, b=0.01)
   assert len(out) == 20
   for step, (m_ele, m_sec) in enumerate(out):
      assert abs(m_ele - m_sec) <= 1e-6 * limit, (step, m_ele, m_sec)
