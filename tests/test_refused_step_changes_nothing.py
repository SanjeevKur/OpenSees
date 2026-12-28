"""The history of the FixedNumIter integrators after a step that failed.

NewmarkHSFixedNumIter, HHTHSFixedNumIter and CollocationHSFixedNumIter keep the
displacements of the last three steps. newStep moves them on, and
revertToLastStep, which the analysis calls after a failure, moves them back:
also after a step newStep had refused before it moved them (dT = 0).
HHTHSFixedNumIter_TP moves them on at commit, so nothing is to be moved back:
after a second failure in a row the response at t was the one of the step before.

The check: two masses on two springs, mass-proportional damping, a sine load,
300 steps of 0.01 s, with two steps of dT = 0 before steps 60, 61, 130 and 200:
the history must be the one without them. The integrators are used as they are
meant to be, with Newton and a fixed number of iterations.
"""

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


CASES = [('NewmarkHSFixedNumIter', (0.5, 0.25)), ('HHTHSFixedNumIter', (0.9,)),
         ('CollocationHSFixedNumIter', (1.4,)), ('HHTHSFixedNumIter_TP', (0.9,))]


def _run(name, args, refuse):
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(0, 0.0); ops.node(1, 1.0); ops.node(2, 2.0); ops.fix(0, 1)
   ops.mass(1, 2.0); ops.mass(2, 1.0)
   ops.uniaxialMaterial('Elastic', 1, 200.0)
   ops.element('zeroLength', 1, 0, 1, '-mat', 1, '-dir', 1)
   ops.element('zeroLength', 2, 1, 2, '-mat', 1, '-dir', 1)
   ops.rayleigh(0.3, 0.0, 0.0, 0.0)
   ops.timeSeries('Trig', 1, 0.0, 50.0, 0.9, '-factor', 1.0)
   ops.pattern('Plain', 1, 1); ops.load(1, 3.0); ops.load(2, 2.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('FixedNumIter', 5); ops.algorithm('Newton'); ops.integrator(name, *args)
   ops.analysis('Transient')
   h = []
   for i in range(300):
      if refuse and i in (60, 61, 130, 200):
         for _ in range(2):
            assert ops.analyze(1, 0.0) != 0
      assert ops.analyze(1, 0.01) == 0
      h.append(ops.nodeDisp(2, 1))
   ops.wipe()
   return h


@pytest.mark.parametrize('name, args', CASES, ids=[c[0] for c in CASES])
def test_a_refused_step_changes_nothing(name, args):
   ref = _run(name, args, False)
   h = _run(name, args, True)
   peak = max(abs(v) for v in ref)
   assert max(abs(a - b) for a, b in zip(h, ref)) <= 1e-12 * peak
