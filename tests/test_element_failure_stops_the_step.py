"""An element that fails to update stops the step, under every integrator.

A mass on a truss of BoucWenOriginal. The material looks for its hardening
variable z by iteration; with few iterations allowed it does not find it in a
larger step, and reports that. ArcLength, ArcLength1,
CentralDifferenceAlternative, CentralDifferenceNoDamping, and with
-updateElemDisp the commits of AlphaOS, AlphaOSGeneralized, their _TP kinds,
HHTExplicit, HHTGeneralizedExplicit and KRAlphaExplicit dropped that report and
returned 0 with a wrong force in the truss; LoadControl, DisplacementControl
and Newmark are the controls.

The oracle is the equation of the material, solved here by bisection: in every
accepted step the force of the truss is the force of its elongation. After a
refused step the model is back in the last accepted one, at the same time and
displacement, and the step is refused again.
"""

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


E, FY, ALPHA = 1000.0, 2.0, 0.05


def _truss(series, load, iterations):
   ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
   ops.node(1, 0.0, 0.0); ops.node(2, 0.0, 1.0); ops.fix(1, 1, 1); ops.fix(2, 1, 0); ops.mass(2, 1.0, 1.0)
   ops.uniaxialMaterial('BoucWenOriginal', 1, E, FY, ALPHA, 0.0, 2.0, 2.0, 0.5, 0.5, 1e-10, iterations)
   ops.element('truss', 1, 1, 2, 1.0, 1)
   ops.timeSeries(series, 1); ops.pattern('Plain', 1, 1); ops.load(2, 0.0, load)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-8, 30)


def _hardening(z0, r):
   """z after an increment of r yield strains: z = z0 + r (1 - z^2 (1 + sign(r z))/2)."""
   low, high = -2.0, 2.0
   for _ in range(100):
      z = 0.5*(low + high)
      if z - z0 - r*(1.0 - (z*z if r*z >= 0.0 else 0.0)) < 0.0:
         low = z
      else:
         high = z
   return z


def _run(step, steps):
   """Steps until one is refused; whether one was refused."""
   state, z = (ops.getTime(), ops.nodeDisp(2, 2)), 0.0
   for n in range(steps):
      if step() < 0:
         for _ in range(2):
            assert (ops.getTime(), ops.nodeDisp(2, 2)) == state
            assert step() < 0
         return True
      before, state = state, (ops.getTime(), ops.nodeDisp(2, 2))
      z = _hardening(z, E*(state[1] - before[1])/FY)
      force = (1.0 - ALPHA)*FY*z + ALPHA*E*state[1]
      assert ops.basicForce(1)[0] == pytest.approx(force, abs=1e-7), 'step %d' % (n + 1)
   return False


STATIC = [('LoadControl', 0.05), ('DisplacementControl', 2, 2, 1e-4), ('ArcLength', 1e-4, 1e-12),
          ('ArcLength1', 1e-4, 1e-12)]


@pytest.mark.parametrize('integrator', STATIC, ids=[i[0] for i in STATIC])
def test_a_static_step(integrator):
   _truss('Linear', 1.0, 2)
   ops.algorithm('Newton'); ops.integrator(*integrator); ops.analysis('Static')
   refused = _run(lambda: ops.analyze(1), 20)
   ops.wipe()
   assert refused


UPDATE = '-updateElemDisp'
TRANSIENT = [('Newmark', 0.5, 0.25), ('CentralDifferenceAlternative',), ('CentralDifferenceNoDamping',),
             ('AlphaOS', 0.9, UPDATE), ('AlphaOSGeneralized', 0.9, UPDATE), ('AlphaOS_TP', 0.9, UPDATE),
             ('AlphaOSGeneralized_TP', 0.9, UPDATE), ('HHTExplicit', 0.55, UPDATE),
             ('HHTGeneralizedExplicit', 0.9, 0.5, UPDATE), ('KRAlphaExplicit', 0.9, UPDATE)]


@pytest.mark.parametrize('integrator', TRANSIENT, ids=[i[0] for i in TRANSIENT])
def test_a_transient_step(integrator):
   """Sixty sudden loads: under some of them the prediction of a step passes
   and only the displacement of its solution, which the commit gives to the
   elements, makes the element fail."""
   dt = 0.002 if integrator[0] == 'HHTExplicit' else 0.005
   refusals = 0
   for i in range(60):
      _truss('Constant', 0.5 + 0.25*i, 4)
      ops.algorithm('Newton' if integrator[0] == 'Newmark' else 'Linear')
      ops.integrator(*integrator); ops.analysis('Transient')
      refusals += _run(lambda: ops.analyze(1, dt), 30)
      ops.wipe()
   assert refusals > 30


# ------------------------------------------------------------------ and the analysis can go on

def _go_on(integrator, step, P, Q):
   """Short steps, with three attempts of a long one after the fifteenth."""
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 1.0); ops.fix(1, 1); ops.mass(2, 1.0)
   # returns an error for a strain below -0.95
   ops.uniaxialMaterial('ReinforcingSteel', 1, 60.0, 90.0, 1000.0, 50.0, 0.02, 0.15)
   ops.element('truss', 1, 1, 2, 1.0, 1)
   ops.timeSeries('Constant', 1); ops.pattern('Plain', 1, 1); ops.load(2, -P)
   # arrives in the long step only
   ops.timeSeries('Path', 2, '-time', 0.0, 0.03, 0.031, 0.2, 100.0, '-values', 0.0, 0.0, 0.0, 1.0, 1.0)
   ops.pattern('Plain', 2, 2); ops.load(2, -Q)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-10, 30)
   ops.algorithm('Newton' if integrator[0] == 'Newmark' else 'Linear')
   ops.integrator(*integrator); ops.analysis('Transient')
   u, refused = [], 0
   for n in range(45):
      if n == 15 and step:
         refused = sum(ops.analyze(1, step) < 0 for _ in range(3))
         if refused < 3:
            return None, refused
      assert ops.analyze(1, 0.002) == 0, (n, step)
      u.append(ops.nodeDisp(2, 1))
   ops.wipe()
   return u, refused


GO_ON = TRANSIENT + [('ExplicitDifference',)]


@pytest.mark.parametrize('integrator', GO_ON, ids=[i[0] for i in GO_ON])
def test_the_steps_after_a_refused_one(integrator):
   """The refused attempts change nothing: CentralDifferenceNoDamping,
   CentralDifferenceAlternative and ExplicitDifference went on from the end of
   the refused step, AlphaOS and AlphaOSGeneralized from its predictor."""
   refusals = 0
   for P, Q in ((20.0, 0.0), (5.0, 1000.0), (20.0, 3000.0)):
      expected, _ = _go_on(integrator, 0.0, P, Q)
      for step in (0.05, 0.1, 0.2, 0.4, 2.0):
         u, refused = _go_on(integrator, step, P, Q)
         if refused < 3:
            continue
         refusals += 1
         peak = max(abs(v) for v in expected)
         assert max(abs(a - b) for a, b in zip(u, expected)) <= 1e-9*peak, (P, Q, step)
   assert refusals > 0
