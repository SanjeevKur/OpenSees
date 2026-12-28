"""After reset, every integrator starts again from what the nodes hold.

`reset` takes the domain back to its start (Domain::revertToStart) and then
asked the transient integrator to do the same; only four integrators did
anything (Newmark, PFEMIntegrator, KRAlphaExplicit and its _TP form set their
response to zero; GimmeMCK did nothing), the others printed "not yet
implemented" and went on from the response of the run before: the same steps
after a reset were 0.91 to 0.97 of the peak off the first run, every analyze
returning 0. Even the four did not take a start set after the reset
(setNodeVel): they read their response before it.

Now Domain::revertToStart counts the returns to the start, and an analysis
whose integrator is behind starts it again and sets the model up from the
nodes before its next step, so a start set after the reset is taken too. The
whole set-up, because the DOF_Groups of the Transformation and the Lagrange
handler keep displacements and multipliers of the run before.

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


# ------------------------------------------------------------------ after more than the integrator itself

FORMS = [(('Newmark', 0.6, 0.3025, '-form', form), 'Newton', ('NormDispIncr', 1e-12, 20)) for form in 'VA']


@pytest.mark.parametrize('what', ['reset', 'reset, new integrator', 'new integrator, reset', 'reset, eigen'])
@pytest.mark.parametrize('integrator,algorithm,test', CASES + FORMS,
                         ids=IDS + [' '.join(str(a) for a in c[0]) for c in FORMS])
def test_a_tied_node_with_an_element_starts_again(integrator, algorithm, test, what):
   """The group of a tied node kept the displacement of the run before: after
   reset the node was off by it in 13 settings. The same with a new integrator
   next to the reset, and with the model set up by another command after it."""
   _model(integrator, algorithm, test)
   ops.element('zeroLength', 3, 1, 4, '-mat', 1, '-dir', 1)
   def run():
      u = []
      for _ in range(40):
         assert ops.analyze(1, DT) == 0
         u += [ops.nodeDisp(3, 1), ops.nodeDisp(4, 1)]
      return u
   first = run()
   for command in what.split(', '):
      if command == 'reset':
         ops.reset()
      elif command == 'eigen':
         ops.eigen('-fullGenLapack', 1)
      else:
         ops.integrator(*integrator)
   again = run()
   assert _off(first, again) <= 1e-12


@pytest.mark.parametrize('integrator', [('Newmark', 0.5, 0.25), ('KRAlphaExplicit', 0.9), ('KRAlphaExplicit_TP', 0.9)],
                         ids=lambda i: i[0])
def test_the_committed_stiffness_starts_again(integrator):
   """The damping of betaKcomm began with the tangent of the last step of the
   run before, here that of a yielded spring."""
   def model():
      ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
      ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1); ops.mass(2, 1.0)
      ops.uniaxialMaterial('Steel01', 1, 5.0, 100.0, 0.05)
      ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1, '-doRayleigh', 1)
      ops.rayleigh(0.0, 0.0, 0.0, 0.02)
      ops.timeSeries('Constant', 1); ops.pattern('Plain', 1, 1); ops.load(2, 6.0)
      ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
      ops.test('NormDispIncr', 1e-12, 50)
      ops.algorithm('Newton' if integrator[0] == 'Newmark' else 'Linear')
      ops.integrator(*integrator); ops.analysis('Transient')

   def run(n):
      u = []
      for _ in range(n):
         assert ops.analyze(1, 0.01) == 0
         u.append(ops.nodeDisp(2, 1))
      return u
   model()
   first = run(20)
   assert ops.eleResponse(1, 'material', 1, 'tangent')[0] == pytest.approx(5.0)
   ops.reset()
   assert _off(first, run(20)) <= 1e-12


PATHS = [('DisplacementControl', 3, 1, 0.02), ('ArcLength', 0.02, 0.0), ('ArcLength1', 0.02, 0.0),
         ('HSConstraint', 0.02, 1.0, 0.0, 1.0), ('MinUnbalDispNorm', 0.5), ('EQPath', 0.02, 2)]


@pytest.mark.parametrize('held', [3.0, -0.8, 2.0, 0.3])
@pytest.mark.parametrize('integrator', PATHS, ids=lambda i: i[0])
def test_a_path_under_a_constant_load_after_reset(integrator, held):
   """Constant load at node 3, reference load 1 there, two springs of 100. After
   the reset the constant load is out of balance: it was taken for a part of
   the reference load, and most steps failed."""
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   for n in (1, 2, 3):
      ops.node(n, 0.0)
   ops.fix(1, 1)
   ops.uniaxialMaterial('Elastic', 1, 100.0)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.element('zeroLength', 2, 2, 3, '-mat', 1, '-dir', 1)
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(2, held)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormUnbalance', 1e-10, 20); ops.algorithm('Newton')
   ops.integrator('LoadControl', 1.0); ops.analysis('Static')
   assert ops.analyze(1) == 0
   ops.loadConst('-time', 0.0)
   ops.timeSeries('Linear', 2); ops.pattern('Plain', 2, 2); ops.load(3, 1.0)
   ops.integrator(*integrator)
   assert ops.analyze(2) == 0
   ops.reset()
   for _ in range(4):
      before = ops.nodeDisp(3, 1), ops.getTime()
      assert ops.analyze(1) == 0
      load, u2, u3 = ops.getTime(), ops.nodeDisp(2, 1), ops.nodeDisp(3, 1)
      assert u2 == pytest.approx((held + load)/100.0, abs=1e-10)
      assert u3 == pytest.approx((held + 2.0*load)/100.0, abs=1e-10)
      if integrator[0] == 'DisplacementControl':
         assert u3 - before[0] == pytest.approx(0.02, abs=1e-10)


@pytest.mark.parametrize('integrator', PATHS, ids=lambda i: i[0])
def test_a_path_with_multipliers_after_reset(integrator):
   """The multipliers of the run before went into the reference load."""
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   for n in (1, 2, 3):
      ops.node(n, 0.0)
   ops.fix(1, 1)
   ops.uniaxialMaterial('Elastic', 1, 100.0)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.equalDOF(2, 3, 1)
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(3, 1.0)
   ops.constraints('Lagrange'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormUnbalance', 1e-10, 50); ops.algorithm('Newton')
   ops.integrator(*integrator); ops.analysis('Static')

   def run():
      path = []
      for _ in range(5):
         assert ops.analyze(1) == 0
         assert ops.nodeDisp(3, 1) == pytest.approx(ops.getTime()/100.0, abs=1e-10)
         path.append(ops.getTime())
      return path
   first = run()
   ops.reset()
   assert run() == pytest.approx(first, rel=1e-9)


@pytest.mark.parametrize('again', ['the same integrator', 'a new analysis', 'a new integrator'])
def test_a_path_beyond_a_limit_point_starts_again_with_loading(again):
   """A shallow arch, half of it. Beyond its peak the load falls; after a
   reset the first step loads, also when the integrator or the analysis is new."""
   ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
   ops.node(1, 0.0, 0.0); ops.node(2, 10.0, 0.5); ops.fix(1, 1, 1); ops.fix(2, 1, 0)
   ops.uniaxialMaterial('Elastic', 1, 1.0e5); ops.element('corotTruss', 1, 1, 2, 1.0, 1)
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(2, 0.0, -1.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('BandGeneral')
   ops.test('NormDispIncr', 1e-10, 50); ops.algorithm('Newton')
   ops.integrator('ArcLength', 0.05, 0.0); ops.analysis('Static')

   def run():
      path = []
      for _ in range(7):
         assert ops.analyze(1) == 0
         path.append(ops.getTime())
      return path
   first = run()
   assert first[-1] < max(first)
   ops.reset()
   if again == 'a new analysis':
      ops.analysis('Static')
   elif again == 'a new integrator':
      ops.integrator('ArcLength', 0.05, 0.0)
   assert run() == pytest.approx(first, abs=1e-8)


def test_initialize_after_reset():
   _model(('HHT', 0.8), 'Newton', ('NormDispIncr', 1e-12, 20))
   assert ops.analyze(20, DT) == 0
   ops.reset()
   ops.initialize()
   assert ops.getTime() == 0.0
   assert ops.nodeDisp(3, 1) == 0.0
   got = _steps(20)
   _model(('HHT', 0.8), 'Newton', ('NormDispIncr', 1e-12, 20))
   ops.initialize()
   assert _off(_steps(20), got) <= 1e-12
