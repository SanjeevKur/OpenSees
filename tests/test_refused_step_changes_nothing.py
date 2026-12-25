import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# A transient step that newStep refuses (analyze(1, 0.0): dT = 0) must change
# nothing. The integrators below took the committed response as the response
# at t only after their checks; a refused step returned before, and
# revertToLastStep(), which the analysis then calls, set the response to the
# one of the step before: the analysis went one step back (6 to 14 % of the
# peak in this model). They now take it before any check. The three
# HS...FixedNumIter integrators, which move a history of two more steps and
# move it back in revertToLastStep, now move it before any check too;
# HHTHSFixedNumIter_TP moves it at commit and no longer moves it back
# (81 % of the peak).
#
# The check: two masses on two springs, mass-proportional damping, a sine
# load, 300 steps of 0.01 s, with a refused step of dT = 0 before steps 60,
# 61, 130 and 200: the history must be the one without them.

CASES = [
   ('Newmark', (0.5, 0.25)), ('HHT', (0.9,)), ('GeneralizedAlpha', (0.9, 0.8)), ('WilsonTheta', (1.4,)),
   ('Collocation', (1.4,)), ('HHTGeneralized', (0.9,)),
   # (a limit the increments reach: with a larger one the integrator is Newmark)
   ('NewmarkHSIncrLimit', (0.5, 0.25, 0.01)), ('NewmarkHSIncrReduct', (0.5, 0.25, 0.5)),
   ('NewmarkHSFixedNumIter', (0.5, 0.25)),
   ('HHTHSIncrLimit', (0.9, 0.1)), ('HHTHSIncrReduct', (0.9, 0.5)), ('HHTHSFixedNumIter', (0.9,)),
   ('CollocationHSIncrLimit', (1.4, 0.1)), ('CollocationHSIncrReduct', (1.4, 0.5)),
   ('CollocationHSFixedNumIter', (1.4,)),
   ('NewmarkExplicit', (0.5,)), ('HHTExplicit', (0.9,)), ('HHTGeneralizedExplicit', (0.9, 0.8)),
   ('AlphaOS', (0.9,)), ('AlphaOSGeneralized', (0.9,)), ('KRAlphaExplicit', (0.9,)), ('KRAlphaExplicit_TP', (0.9,)),
   # moves its history on at commit but moved it back in revertToLastStep
   ('HHTHSFixedNumIter_TP', (0.9,)),
   # already right before the change (the response at t is taken at commit): controls
   ('HHT_TP', (0.9,)), ('HHTGeneralized_TP', (0.9,)),
]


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
   ops.test('NormUnbalance', 1e-9, 30); ops.algorithm('Linear'); ops.integrator(name, *args)
   ops.analysis('Transient')
   h = []
   for i in range(300):
      if refuse and i in (60, 61, 130, 200):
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


def test_the_cases_use_their_own_integrators():
   # the integrator command does not raise when its arguments are wrong (the
   # analysis then uses another integrator): every case's history must differ
   # from Newmark's average acceleration one
   newmark = _run('Newmark', (0.5, 0.25), False)
   for name, args in CASES[1:]:
      h = _run(name, args, False)
      assert max(abs(a - b) for a, b in zip(h, newmark)) > 1e-9, name
