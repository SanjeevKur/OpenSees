"""An element that fails to update stops the step, under every integrator.

A cantilever of one forceBeamColumn with a single iteration and a tolerance out
of its reach yields at a moment of 2.0: from then on the element reports that
it found no forces in balance with its sections. ArcLength, ArcLength1,
CentralDifferenceAlternative, CentralDifferenceNoDamping, and with
-updateElemDisp the commits of AlphaOS, AlphaOSGeneralized, their _TP kinds,
HHTExplicit, HHTGeneralizedExplicit and KRAlphaExplicit dropped that report and
returned 0 with the element out of balance; LoadControl, DisplacementControl
and Newmark are the controls.

The oracle is the element itself: in an accepted step its end moment is the
moment of its section at that end. After the refused step the model is back in
the last accepted one, at the same time and displacement. Tried again, the step
is refused again or in balance: after a refusal the element begins its iteration
in another way, and with one iteration allowed that can decide.

A model restored from a database whose element cannot take its state fails the
restore in the same way.
"""

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


def _cantilever(series, load):
   ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 3)
   ops.node(1, 0.0, 0.0); ops.node(2, 1.0, 0.0); ops.fix(1, 1, 1, 1); ops.mass(2, 1.0, 1.0, 1.0)
   b, EI = 1.0/64.0, 1000.0
   ops.uniaxialMaterial('Hardening', 1, EI, 2.0, 0.0, b*EI/(1.0 - b)); ops.uniaxialMaterial('Elastic', 2, 1.0e4)
   ops.section('Aggregator', 1, 2, 'P', 1, 'Mz')
   ops.geomTransf('Linear', 1); ops.beamIntegration('Lobatto', 1, 1, 5)
   ops.element('forceBeamColumn', 1, 1, 2, 1, 1, '-iter', 1, 1e-14)
   ops.timeSeries(series, 1); ops.pattern('Plain', 1, 1); ops.load(2, 0.0, load, 0.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-8, 30)


def _moment_in_balance():
   end, section = ops.eleResponse(1, 'forces')[2], ops.eleResponse(1, 'section', 1, 'force')[1]
   assert abs(abs(end) - abs(section)) <= 1e-9, 'time %g' % ops.getTime()
   return abs(section)


def _run(step, steps):
   """Steps until one is refused: the number accepted, the largest moment, and
   whether a step was refused."""
   state, largest = (ops.getTime(), ops.nodeDisp(2, 2)), 0.0
   for accepted in range(steps):
      if step() < 0:
         for _ in range(2):
            assert (ops.getTime(), ops.nodeDisp(2, 2)) == state
            if step() == 0:
               _moment_in_balance()
               break
         return accepted, largest, True
      state = (ops.getTime(), ops.nodeDisp(2, 2))
      largest = max(largest, _moment_in_balance())
   return steps, largest, False


STATIC = [('LoadControl', 0.05), ('DisplacementControl', 2, 2, 1e-4), ('ArcLength', 1e-4, 1e-12),
          ('ArcLength1', 1e-4, 1e-12)]


@pytest.mark.parametrize('integrator', STATIC, ids=[i[0] for i in STATIC])
def test_a_static_step(integrator):
   _cantilever('Linear', 1.0)
   ops.algorithm('Newton'); ops.integrator(*integrator); ops.analysis('Static')
   accepted, largest, refused = _run(lambda: ops.analyze(1), 200)
   ops.wipe()
   assert refused and accepted >= 3 and largest > 1.0     # it went on to about the yield moment


UPDATE = '-updateElemDisp'
TRANSIENT = [('Newmark', 0.5, 0.25), ('CentralDifferenceAlternative',), ('CentralDifferenceNoDamping',),
             ('AlphaOS', 0.9, UPDATE), ('AlphaOSGeneralized', 0.9, UPDATE), ('AlphaOS_TP', 0.9, UPDATE),
             ('AlphaOSGeneralized_TP', 0.9, UPDATE), ('HHTExplicit', 0.7, UPDATE),
             ('HHTGeneralizedExplicit', 0.9, 0.5, UPDATE), ('KRAlphaExplicit', 0.9, UPDATE)]


@pytest.mark.parametrize('integrator', TRANSIENT, ids=[i[0] for i in TRANSIENT])
def test_a_transient_step(integrator):
   """Sixty sudden loads: under some of them the prediction of a step passes
   and only the displacement of its solution, which the commit gives to the
   elements, makes the element fail."""
   refusals = 0
   for i in range(60):
      _cantilever('Constant', 1.0 + 0.5*i)
      ops.algorithm('Newton' if integrator[0] == 'Newmark' else 'Linear')
      ops.integrator(*integrator); ops.analysis('Transient')
      refusals += _run(lambda: ops.analyze(1, 0.005), 30)[2]
      ops.wipe()
   assert refusals > 30


@pytest.mark.parametrize('fresh', [False, True], ids=['into_the_same_model', 'into_a_new_model'])
@pytest.mark.parametrize('iterations', [1, 50])
def test_a_restored_element_that_refuses_its_state(iterations, fresh, tmp_path):
   """A truss whose node is moved to 0.01 before the model is saved: at the
   restore its material looks for its hardening variable z, the root of
   z - r (1 - z) with r = 5 the strain in yield strains. With 50 iterations
   it finds it; with one it cannot, and the restore said it had succeeded with
   no force in the truss."""
   def start():
      ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   start(); ops.node(1, 0.0); ops.node(2, 1.0); ops.fix(1, 1)
   E, fy, alpha, moved = 1000.0, 2.0, 0.02, 0.01
   ops.uniaxialMaterial('BoucWenOriginal', 1, E, fy, alpha, 0.0, 2.0, 1.0, 0.5, 0.5, 1e-12, iterations)
   ops.element('truss', 1, 1, 2, 1.0, 1); ops.setNodeDisp(2, 1, moved, '-commit')
   ops.database('File', str(tmp_path/'state')); ops.save(1)
   if fresh:
      start(); ops.database('File', str(tmp_path/'state'))
   if iterations == 1:
      with pytest.raises(Exception):
         ops.restore(1)
   else:
      ops.restore(1)
      r = moved*E/fy
      z = r/(1.0 + r)
      assert ops.basicForce(1)[0] == pytest.approx((1.0 - alpha)*fy*z + alpha*E*moved, rel=1e-9)
   ops.wipe()
