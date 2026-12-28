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
   last, loads = 0.0, []
   while last < 1.2:
      assert ops.analyze(1) == 0
      v = -ops.nodeDisp(2, 2)
      assert v > last
      assert ops.getTime() == pytest.approx(load(v), abs=1e-5)
      last = v
      loads.append(ops.getTime())
   # steps of the load alone, which Python takes for a name it does not know, are
   # on the curve too, but jump over the part between the limit points
   limit = max(load(i*H/1000) for i in range(1000))
   assert min(loads) == pytest.approx(-limit, rel=1e-2)
