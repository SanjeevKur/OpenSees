"""After reset, a static integrator starts with the step it was given.

A static integrator keeps more than the nodes hold: the length of its last
step, which LoadControl, DisplacementControl, MinUnbalDispNorm and
HarmonicSteadyState adapt to the number of iterations, and the sign of its
last load increment, with which ArcLength, ArcLength1, HSConstraint and
MinUnbalDispNorm start the next step. `reset` took the domain back to its
start and left these as they were. With one Steel02 spring,
LoadControl 0.1 4 0.001 1.0 went to the loads 0.1, 0.5, 1.5 and after reset to
1.0, 2.0, 3.0; an arc-length run reset beyond a limit point went off in the
opposite direction, since its last load increment had been negative. Every
step was in equilibrium, so nothing told.

The integrator's revertToStart(), which each analysis now calls at its first
step after the reset, gives it the state it was created with.
domainChanged() does not: a model changed in the middle of an analysis keeps
the step reached.
"""

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


ADAPTIVE = [('LoadControl', 0.1, 4, 0.001, 1.0),
            ('DisplacementControl', 2, 1, 0.001, 4, 0.0001, 0.01),
            ('MinUnbalDispNorm', 0.1, 4, 0.001, 1.0),
            ('MinUnbalDispNorm', 0.1, 4, 0.001, 1.0, '-det'),
            ('HarmonicSteadyState', 0.1, 6.0, 4, 0.001, 1.0)]
SIGNED = [('ArcLength', 0.05, 0.0), ('ArcLength1', 0.05, 0.0), ('HSConstraint', 0.05, 1.0, 0.0),
          ('MinUnbalDispNorm', 0.2, 1, 0.2, 0.2), ('MinUnbalDispNorm', 0.2, 1, 0.2, 0.2, '-det')]


def _name(integrator):
   return ' '.join(str(a) for a in integrator)


def _analysis(integrator):
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-10, 50); ops.algorithm('Newton')
   ops.integrator(*integrator); ops.analysis('Static')


def _spring(integrator):
   """One Steel02 spring, yielding at a load of 2."""
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1)
   ops.uniaxialMaterial('Steel02', 1, 2.0, 400.0, 0.05, 18.0, 0.925, 0.15)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(2, 1.0)
   _analysis(integrator)


def _arch(integrator):
   """Half of a shallow arch: the load rises to a limit point and falls."""
   ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
   ops.node(1, 0.0, 0.0); ops.node(2, 10.0, 0.5); ops.fix(1, 1, 1); ops.fix(2, 1, 0)
   ops.uniaxialMaterial('Elastic', 1, 1.0e5)
   ops.element('corotTruss', 1, 1, 2, 1.0, 1)
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(2, 0.0, -1.0)
   _analysis(integrator)


def _steps(n, dof):
   path = []
   for _ in range(n):
      assert ops.analyze(1) == 0
      path.append((ops.getTime(), ops.nodeDisp(2, dof)))
   return path


def _same(first, second):
   for a, b in zip(first, second):
      assert b == pytest.approx(a, rel=1e-9, abs=1e-12)


@pytest.mark.parametrize('integrator', ADAPTIVE, ids=_name)
def test_the_step_length_starts_again(integrator):
   _spring(integrator)
   first = _steps(6, 1)
   lengths = [b[0] - a[0] for a, b in zip([(0.0, 0.0)] + first, first)]
   assert max(lengths) > 1.5*min(lengths)       # the length was adapted
   ops.reset()
   _same(first, _steps(6, 1))


@pytest.mark.parametrize('integrator', SIGNED, ids=_name)
def test_a_reset_beyond_the_limit_point_starts_loading_again(integrator):
   _arch(integrator)
   first = _steps(16, 2)
   assert first[-1][0] < first[-2][0]            # the load was falling
   ops.reset()
   _same(first, _steps(16, 2))


@pytest.mark.parametrize('integrator', ADAPTIVE, ids=_name)
def test_the_step_length_starts_again_with_a_changed_model(integrator):
   """The model is changed too, so the analysis is set up anew as a whole."""
   _spring(integrator)
   first = _steps(5, 1)
   ops.reset()
   ops.node(9, 0.0); ops.fix(9, 1)
   _same(first, _steps(5, 1))


@pytest.mark.parametrize('integrator', ADAPTIVE, ids=_name)
def test_a_model_changed_in_the_middle_keeps_the_step(integrator):
   _spring(integrator)
   whole = _steps(6, 1)
   _spring(integrator)
   _steps(3, 1)
   ops.node(9, 0.0); ops.fix(9, 1)
   _same(whole[3:], _steps(3, 1))


def test_an_integrator_given_after_the_reset_uses_its_own_step():
   _spring(ADAPTIVE[0])
   _steps(5, 1)
   ops.reset()
   ops.integrator('LoadControl', 0.25)
   assert [t for t, _ in _steps(3, 1)] == pytest.approx([0.25, 0.5, 0.75], rel=1e-12)
