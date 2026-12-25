try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# Linear, Newton, ModifiedNewton, BFGS and Broyden accepted -secant and set the
# tangent flag CURRENT_SECANT, which no integrator forms (StaticIntegrator has no
# branch for it, Newmark prints "unknown FLAG") and no element provides: the
# system matrix was left unformed. On an elastic truss (k = 100, F = 1, so
# u = 0.01) Newton and ModifiedNewton failed, Linear returned success with
# u = 1.0 (a hundred times too large) and BFGS and Broyden returned 0.01 only
# because their updates recovered after the failed solve. The option is now
# refused, with a message, when the algorithm is defined.

ALGORITHMS = ['Linear', 'Newton', 'ModifiedNewton', 'BFGS', 'Broyden']


def _truss():
   ops.wipe()
   ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0)
   ops.node(2, 1.0)
   ops.fix(1, 1)
   ops.uniaxialMaterial('Elastic', 1, 100.0)
   ops.element('Truss', 1, 1, 2, 1.0, 1)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.load(2, 1.0)
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('BandGeneral')
   ops.test('NormDispIncr', 1.0e-12, 10, 0)


@pytest.mark.parametrize('algorithm', ALGORITHMS)
def test_secant_is_refused_with_a_message(algorithm, capfd):
   _truss()
   try:
      ops.algorithm(algorithm, '-secant')
   except Exception:
      pass        # where the interpreter reports a refused algorithm as an error
   err = capfd.readouterr().err
   assert '-secant is not available' in err, err
   ops.wipe()


@pytest.mark.parametrize('algorithm', ALGORITHMS)
@pytest.mark.parametrize('transient', [False, True])
def test_secant_never_gives_a_wrong_answer(algorithm, transient):
   # whatever the interpreter does with the refused command, an analysis that
   # completes must have the right displacement
   _truss()
   try:
      ops.algorithm(algorithm, '-secant')
   except Exception:
      pass
   if transient:
      ops.integrator('Newmark', 0.5, 0.25)
      ops.analysis('Transient')
      rc = ops.analyze(1, 1.0)
   else:
      ops.integrator('LoadControl', 1.0)
      ops.analysis('Static')
      rc = ops.analyze(1)
   if rc == 0:
      assert ops.nodeDisp(2, 1) == pytest.approx(0.01, rel=1e-12)
   ops.wipe()
