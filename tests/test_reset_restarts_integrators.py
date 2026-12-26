"""After reset, every integrator starts again from what the nodes hold.

`reset` takes the domain back to its start (Domain::revertToStart) and then
asked the transient integrator to do the same; only four integrators did
anything (Newmark, PFEMIntegrator, KRAlphaExplicit and its _TP form set their
response to zero; GimmeMCK did nothing), the others printed "not yet
implemented" and went on from the response of the run before: the same steps
after a reset were 0.91 to 0.97 of the peak off the first run, every analyze
returning 0. Even the four did not take a start set after the reset
(setNodeVel): they read their response before it.

Now Domain::revertToStart counts the returns to the start, and every analysis
whose count is behind starts its integrator again from the nodes before its
next step (the integrator's domainChanged(), which reads the nodes and starts
a multi-step history again), so a start set after the reset is taken too. The
model is left as it is (no renumbering, no new system of equations).

The checks, on two masses on springs with Rayleigh damping, a third node tied
to the second (equalDOF, Transformation) and a load that is not zero at the
start (a constant part and a sine):
- every transient integrator gives the same steps after reset and setTime 0
  as before, to 1e-12 of the peak;
- a velocity set after the reset gives the run of a fresh model started with
  that velocity;
- a reset followed by setTime T gives the run of a fresh model started at T;
- a reset between a static and a transient stage gives both stages again;
- a static analysis gives the same steps after reset.
"""

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


IMPLICIT = [('Newmark', 0.5, 0.25), ('HHT', 0.8), ('HHTGeneralized', 0.8), ('GeneralizedAlpha', 0.9, 0.8),
            ('TRBDF2',), ('TRBDF3',), ('Houbolt',), ('BackwardEuler',), ('BackwardEuler', 1),
            ('Collocation', 1.2), ('WilsonTheta', 1.4), ('HHT_TP', 0.8), ('HHTGeneralized_TP', 0.8),
            ('NewmarkHSIncrLimit', 0.5, 0.25, 10.0), ('HHTHSIncrLimit', 0.8, 10.0)]
EXPLICIT = [('CentralDifference',), ('NewmarkExplicit', 0.5), ('HHTExplicit', 0.9), ('HHTExplicit_TP', 0.9),
            ('HHTGeneralizedExplicit', 0.9, 0.5), ('HHTGeneralizedExplicit_TP', 0.9, 0.5), ('AlphaOS', 0.9),
            ('AlphaOS_TP', 0.9), ('AlphaOSGeneralized', 0.9), ('AlphaOSGeneralized_TP', 0.9),
            ('KRAlphaExplicit', 0.9), ('KRAlphaExplicit_TP', 0.9), ('ExplicitDifference',)]
FIXED_ITER = [('NewmarkHSFixedNumIter', 0.5, 0.25), ('HHTHSFixedNumIter', 0.8),
              ('HHTHSFixedNumIter_TP', 0.8), ('CollocationHSFixedNumIter', 1.2)]

CASES = ([(i, 'Newton', ('NormDispIncr', 1e-12, 20)) for i in IMPLICIT]
         + [(i, 'Linear', ('NormDispIncr', 1e-12, 20)) for i in EXPLICIT]
         + [(i, 'Newton', ('FixedNumIter', 5)) for i in FIXED_ITER])
IDS = [' '.join(str(a) for a in c[0]) for c in CASES]

DT = 0.005


def _model(integrator, algorithm, test, sine=True):
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 0.0); ops.node(3, 0.0); ops.node(4, 0.0)
   ops.fix(1, 1); ops.mass(2, 2.0); ops.mass(3, 1.0); ops.mass(4, 0.5)
   ops.uniaxialMaterial('Elastic', 1, 200.0)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.element('zeroLength', 2, 2, 3, '-mat', 1, '-dir', 1)
   ops.equalDOF(3, 4, 1)
   ops.rayleigh(0.3, 0.0, 0.002, 0.0)
   ops.timeSeries('Constant', 1); ops.pattern('Plain', 1, 1); ops.load(3, 1.5)
   if sine:
      ops.timeSeries('Trig', 2, 0.0, 100.0, 0.45); ops.pattern('Plain', 2, 2); ops.load(2, 2.0)
   ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test(*test); ops.algorithm(algorithm); ops.integrator(*integrator)
   ops.analysis('Transient')


def _steps(n, dt=DT):
   u = []
   for _ in range(n):
      assert ops.analyze(1, dt) == 0
      u.append(ops.nodeDisp(3, 1))
   return u


def _off(a, b):
   peak = max(abs(v) for v in a)
   return max(abs(x - y) for x, y in zip(a, b)) / peak


@pytest.mark.parametrize('integrator,algorithm,test', CASES, ids=IDS)
def test_the_same_steps_after_reset(integrator, algorithm, test):
   _model(integrator, algorithm, test)
   first = _steps(80)
   ops.reset(); ops.setTime(0.0)
   again = _steps(80)
   ops.wipe()
   assert _off(first, again) <= 1e-12


def test_the_capability_is_named():
   assert 'resetRestartsIntegrator' in ops.capabilities()


@pytest.mark.parametrize('integrator,algorithm,test', CASES, ids=IDS)
def test_the_same_steps_after_reset_from_the_calculated_accelerations(integrator, algorithm, test):
   _model(integrator, algorithm, test)
   assert ops.startAcceleration() == 0
   start = ops.nodeAccel(3, 1)
   assert start == pytest.approx(1.5/(1.0 + 0.5), rel=1e-8)
   first = _steps(80)
   ops.reset(); ops.setTime(0.0)
   assert ops.startAcceleration() == 0
   assert ops.nodeAccel(3, 1) == pytest.approx(start, rel=1e-12)
   again = _steps(80)
   ops.wipe()
   assert _off(first, again) <= 1e-12


VELOCITY = [c for c in CASES if c[0][0] in ('Newmark', 'HHT', 'TRBDF2', 'Houbolt', 'KRAlphaExplicit',
                                               'KRAlphaExplicit_TP', 'HHT_TP', 'CentralDifference')]


@pytest.mark.parametrize('integrator,algorithm,test', VELOCITY, ids=[' '.join(str(a) for a in c[0]) for c in VELOCITY])
def test_a_velocity_set_after_reset_is_taken(integrator, algorithm, test):
   _model(integrator, algorithm, test)
   ops.setNodeVel(2, 1, 0.7, '-commit'); ops.setNodeVel(3, 1, -0.4, '-commit'); ops.setNodeVel(4, 1, -0.4, '-commit')
   fresh = _steps(60)
   _model(integrator, algorithm, test)
   _steps(37)
   ops.reset(); ops.setTime(0.0)
   ops.setNodeVel(2, 1, 0.7, '-commit'); ops.setNodeVel(3, 1, -0.4, '-commit'); ops.setNodeVel(4, 1, -0.4, '-commit')
   after = _steps(60)
   ops.wipe()
   assert _off(fresh, after) <= 1e-12


@pytest.mark.parametrize('integrator,algorithm,test', [CASES[0], CASES[1], CASES[11], CASES[15]],
                         ids=[IDS[0], IDS[1], IDS[11], IDS[15]])
def test_reset_then_a_start_time_other_than_zero(integrator, algorithm, test):
   _model(integrator, algorithm, test)
   ops.setTime(0.3)
   fresh = _steps(50)
   _model(integrator, algorithm, test)
   _steps(23)
   ops.reset(); ops.setTime(0.3)
   after = _steps(50)
   ops.wipe()
   assert _off(fresh, after) <= 1e-12


def _staged(integrator, algorithm, test, reset_first):
   # a static stage under the constant load, then the transient stage; only
   # the constant pattern, as reset does not undo loadConst (a pattern frozen
   # at its value of the first stage stays frozen)
   _model(integrator, algorithm, test, sine=False)
   if reset_first:
      ops.integrator('LoadControl', 0.25); ops.analysis('Static')
      assert ops.analyze(4) == 0
      ops.loadConst('-time', 0.0)
      ops.integrator(*integrator); ops.analysis('Transient')
      _steps(30)
      ops.reset(); ops.setTime(0.0)
   ops.integrator('LoadControl', 0.25); ops.analysis('Static')
   u = []
   for _ in range(4):
      assert ops.analyze(1) == 0
      u.append(ops.nodeDisp(3, 1))
   ops.loadConst('-time', 0.0)
   ops.integrator(*integrator); ops.analysis('Transient')
   u += _steps(30)
   ops.wipe()
   return u


@pytest.mark.parametrize('integrator,algorithm,test', [CASES[0], CASES[1], CASES[4], CASES[11]],
                         ids=[IDS[0], IDS[1], IDS[4], IDS[11]])
def test_reset_between_a_static_and_a_transient_stage(integrator, algorithm, test):
   assert _off(_staged(integrator, algorithm, test, False), _staged(integrator, algorithm, test, True)) <= 1e-12


@pytest.mark.parametrize('static', [('LoadControl', 0.1), ('DisplacementControl', 3, 1, 0.002)])
def test_a_static_analysis_gives_the_same_steps_after_reset(static):
   _model(('Newmark', 0.5, 0.25), 'Newton', ('NormDispIncr', 1e-12, 20))
   ops.integrator(*static); ops.analysis('Static')
   def run():
      u = []
      for _ in range(12):
         assert ops.analyze(1) == 0
         u.append(ops.nodeDisp(3, 1))
      return u
   first = run()
   ops.reset(); ops.setTime(0.0)
   again = run()
   ops.wipe()
   assert _off(first, again) <= 1e-12
