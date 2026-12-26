"""The unbalance the _TP integrators keep from one step for the next.

Four things were wrong in it.

  Element state: AlphaOS_TP and AlphaOSGeneralized_TP add K (U - Upt) to the
     forces of the elements, which are at the predictor Upt. Elements that take
     their force from the nodes (elasticBeamColumn) had it twice: the response
     grew without limit at time steps where the method is stable. And
     HHTHSFixedNumIter_TP corrected the displacements at its commit without
     telling the elements: with a test met before the last iteration the rest
     of the step was missing in their forces.
  Constraints: what a penalty or Lagrange constraint did not fulfil at the end
     of a step was kept too, and came back with the opposite sign: an imposed
     displacement was missed by its first error, up and down, for ever.
  Modal damping: its force replaced the kept unbalance instead of being added.

The oracles are exact. For elastic members and a linear solution the operator
splitting kinds are their implicit partners. An imposed displacement is the one
imposed. Modal damping of the only mode of a mass is mass proportional damping.
"""

import math

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


BEAMS = ['elasticBeamColumn', 'forceBeamColumn', 'dispBeamColumn']
IMPLICIT = ('Newton', ('NormDispIncr', 1e-10, 30))
LINEAR = ('Linear', ('NormDispIncr', 1e-12, 30))
FIXED = ('Newton', ('FixedNumIter', 5))
FORWARD = [(('HHT_TP', 0.8), IMPLICIT), (('HHTGeneralized_TP', 0.8), IMPLICIT), (('HHTHSFixedNumIter_TP', 0.8), FIXED),
           (('HHTHSIncrLimit_TP', 0.8, 1.0e3), IMPLICIT), (('AlphaOS_TP', 0.8), LINEAR),
           (('AlphaOSGeneralized_TP', 0.8), LINEAR)]
EXPLICIT = [(('HHTExplicit_TP', 0.8), LINEAR), (('HHTGeneralizedExplicit_TP', 0.8, 0.5), LINEAR)]


def _start(ndm=2, ndf=3):
   ops.wipe(); ops.model('basic', '-ndm', ndm, '-ndf', ndf)


def _analysis(integrator, how, handler=('Plain',)):
   ops.constraints(*handler); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test(*how[1]); ops.algorithm(how[0]); ops.integrator(*integrator); ops.analysis('Transient')


def _beam(tag, i, j, kind, EA=1.0e4, EI=(4.0*math.pi)**2/3.0):
   if tag == 1:
      ops.geomTransf('Linear', 1); ops.uniaxialMaterial('Elastic', 1, EI); ops.uniaxialMaterial('Elastic', 2, EA)
      ops.section('Aggregator', 1, 2, 'P', 1, 'Mz'); ops.beamIntegration('Lobatto', 1, 1, 5)
   if kind == 'elasticBeamColumn':
      ops.element(kind, tag, i, j, EA, 1.0, EI, 1)
   else:
      ops.element(kind, tag, i, j, 1, 1)


def _steps(dt, steps, response):
   values = []
   for _ in range(steps):
      assert ops.analyze(1, dt) == 0
      values.append(response())
   ops.wipe()
   return values


def _cantilever(integrator, how, kind, dt):
   _start()
   ops.node(1, 0.0, 0.0); ops.node(2, 1.0, 0.0); ops.fix(1, 1, 1, 1); ops.mass(2, 1.0, 1.0, 0.01)
   _beam(1, 1, 2, kind)
   ops.timeSeries('Trig', 1, 0.0, 100.0, 1.3); ops.pattern('Plain', 1, 1); ops.load(2, 0.0, 10.0, 0.0)
   _analysis(integrator, how)
   return _steps(dt, int(2.0/dt), lambda: ops.nodeDisp(2, 2))


def _off(values, right):
   return max(abs(v - r) for v, r in zip(values, right))/max(abs(r) for r in right)


@pytest.mark.parametrize('dt', [0.005, 0.02, 0.04])
@pytest.mark.parametrize('kind', BEAMS)
@pytest.mark.parametrize('integrator, partner', [
   (('AlphaOS_TP', 0.8), ('HHT_TP', 0.8)), (('AlphaOS_TP', 0.8, '-updateElemDisp'), ('HHT_TP', 0.8)),
   (('AlphaOSGeneralized_TP', 0.8), ('HHTGeneralized_TP', 0.8)),
   (('AlphaOSGeneralized_TP', 0.8, '-updateElemDisp'), ('HHTGeneralized_TP', 0.8))], ids=lambda p: '_'.join(map(str, p)))
def test_operator_splitting_is_the_implicit_method_for_elastic_members(integrator, partner, kind, dt):
   assert _off(_cantilever(integrator, LINEAR, kind, dt), _cantilever(partner, IMPLICIT, kind, dt)) < 1e-9


@pytest.mark.parametrize('test', [('FixedNumIter', 5), ('NormDispIncr', 1e-1, 10), ('NormDispIncr', 1.0, 25)],
                         ids=lambda t: '_'.join(map(str, t)))
@pytest.mark.parametrize('kind', BEAMS)
def test_the_correction_at_the_commit_reaches_the_kept_forces(kind, test):
   right = _cantilever(('HHTGeneralized_TP', 0.8), IMPLICIT, kind, 0.01)
   assert _off(_cantilever(('HHTHSFixedNumIter_TP', 0.8), ('Newton', test), kind, 0.01), right) < 1e-9


@pytest.mark.parametrize('handler, tolerance', [(('Transformation',), 1e-12), (('Lagrange',), 1e-9),
                                                (('Penalty', 1e8, 1e8), 1e-4)], ids=lambda p: str(p[0]) if isinstance(p, tuple) else '')
@pytest.mark.parametrize('integrator, how', FORWARD, ids=lambda p: str(p[0]))
def test_an_imposed_displacement(integrator, how, handler, tolerance):
   """Two beams tied by equalDOF, the far end moved along the axis as sin(7 t)."""
   _start()
   for tag, x in ((1, 0.0), (2, 1.0), (3, 1.0), (4, 2.0)):
      ops.node(tag, x, 0.0); ops.mass(tag, 1.0, 1.0, 0.05)
   ops.fix(1, 1, 1, 1)
   _beam(1, 1, 2, 'forceBeamColumn', EA=1.0e3); _beam(2, 3, 4, 'forceBeamColumn', EA=1.0e3)
   ops.equalDOF(2, 3, 1, 2, 3)
   ops.timeSeries('Trig', 1, 0.0, 100.0, 1.3); ops.pattern('Plain', 1, 1); ops.load(4, 0.0, 10.0, 0.0)
   ops.timeSeries('Trig', 2, 0.0, 100.0, 0.9); ops.pattern('Plain', 2, 2); ops.sp(4, 1, 0.01)
   _analysis(integrator, how, handler)
   values = _steps(0.005, 200, lambda: (ops.getTime(), ops.nodeDisp(4, 1), ops.nodeDisp(3, 2) - ops.nodeDisp(2, 2),
                                        ops.nodeDisp(4, 2)))
   moved = [0.01*math.sin(2.0*math.pi*v[0]/0.9) for v in values]
   assert max(abs(v[1] - m) for v, m in zip(values, moved))/0.01 < tolerance*10.0
   assert max(abs(v[2]) for v in values)/max(abs(v[3]) for v in values) < tolerance


@pytest.mark.parametrize('integrator, how', FORWARD + EXPLICIT, ids=lambda p: str(p[0]))
def test_modal_damping_of_one_mass(integrator, how):
   """These kinds have no matrix for modal damping in their tangent: iterations
   find its force, and the kinds with one iteration take it at the predicted
   velocity, which is 1 to 2 % off here. The response was 57 to 87 % off."""
   ratio, omega = 0.05, 2.0*math.pi
   tolerance = 1e-7 if how is IMPLICIT else 1e-3 if how is FIXED else 0.03

   def run(modal):
      _start(1, 1)
      ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1); ops.mass(2, 1.0)
      ops.uniaxialMaterial('Elastic', 1, omega**2); ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
      if modal:
         ops.eigen('-fullGenLapack', 1); ops.modalDamping(ratio)
      else:
         ops.rayleigh(2.0*ratio*omega, 0.0, 0.0, 0.0)
      ops.timeSeries('Trig', 1, 0.0, 100.0, 1.3); ops.pattern('Plain', 1, 1); ops.load(2, 10.0)
      _analysis(integrator, how)
      return _steps(0.01, 300, lambda: ops.nodeDisp(2, 1))

   assert _off(run(True), run(False)) < tolerance
