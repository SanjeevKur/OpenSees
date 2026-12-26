try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import math
import pytest

# The integrator EQPath, which only Tcl knew: every way of its iterations on the
# path of a shallow arch of one bar, over both limit points. The oracle is the
# closed form of the load.

EA, B, H = 1.0e5, 10.0, 0.5
L0 = math.hypot(B, H)


def load(v):
   length = math.hypot(B, H - v)
   return EA*(L0 - length)/L0*(H - v)/length


def arch():
   ops.wipe()
   ops.model('basic', '-ndm', 2, '-ndf', 2)
   ops.node(1, 0.0, 0.0)
   ops.node(2, B, H)
   ops.fix(1, 1, 1)
   ops.fix(2, 1, 0)
   ops.uniaxialMaterial('Elastic', 1, EA)
   ops.element('corotTruss', 1, 1, 2, 1.0, 1)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.load(2, 0.0, -1.0)
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-10, 200)
   ops.algorithm('Newton')


@pytest.mark.parametrize('kind', range(1, 8))
def test_the_path_over_both_limit_points(kind):
   arch()
   ops.integrator('EQPath', 0.013, kind)
   ops.analysis('Static')
   last = 0.0
   while last < 1.2:
      assert ops.analyze(1) == 0
      v = -ops.nodeDisp(2, 2)
      assert v > last
      assert ops.getTime() == pytest.approx(load(v), abs=1e-5)
      last = v


@pytest.mark.parametrize('kind', range(1, 8))
def test_it_goes_on_beyond_the_peak(kind):
   arch()
   ops.integrator('DisplacementControl', 2, 2, -0.01)
   ops.analysis('Static')
   assert ops.analyze(50) == 0
   ops.integrator('EQPath', 0.01, kind)
   assert ops.analyze(1) == 0
   v = -ops.nodeDisp(2, 2)
   assert v > 0.5
   assert ops.getTime() == pytest.approx(load(v), abs=1e-5)


@pytest.mark.parametrize('arguments', [(), (0.01,), (0.01, 0), (0.01, 8), (0.01, 9),(0.0, 1), (-0.01, 1), (0.01, 1, 1)])
def test_wrong_arguments_are_refused(arguments):
   arch()
   with pytest.raises(Exception):
      ops.integrator('EQPath', *arguments)
