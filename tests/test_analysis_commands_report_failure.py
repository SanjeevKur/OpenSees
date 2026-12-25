import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# The integrator, algorithm and analysis commands printed a warning for an
# unknown type, and the integrator and algorithm commands for arguments their
# parsers refused, and then reported success: the analysis went on with the
# integrator or algorithm set before (or the default), and a script could
# not know. They now report the failure (Python raises, Tcl returns an error).


def _model():
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(0, 0.0); ops.node(1, 1.0); ops.fix(0, 1); ops.mass(1, 1.0)
   ops.uniaxialMaterial('Elastic', 1, 20.0)
   ops.element('zeroLength', 1, 0, 1, '-mat', 1, '-dir', 1)
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(1, 10.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-12, 10)


@pytest.mark.parametrize('cmd, args', [
   ('integrator', ('NoSuchIntegrator', 1.0)),
   ('integrator', ('Newmark', 0.5)),           # Newmark takes 2 or 4 values
   ('integrator', ('HHTGeneralized', 0.9, 0.8)),  # 1 or 4 values
   ('algorithm', ('NoSuchAlgorithm',)),
   ('analysis', ('NoSuchAnalysis',)),
])
def test_a_command_that_makes_nothing_reports_it(cmd, args):
   _model()
   with pytest.raises(Exception):
      getattr(ops, cmd)(*args)
   ops.wipe()


def test_the_commands_still_work():
   # k = 20, P = 10: static u = 0.5
   _model()
   ops.algorithm('Newton'); ops.integrator('LoadControl', 1.0); ops.analysis('Static')
   assert ops.analyze(1) == 0
   assert ops.nodeDisp(1, 1) == pytest.approx(0.5, rel=1e-12)
   ops.wipe()
