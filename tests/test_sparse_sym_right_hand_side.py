"""system SparseSYM solves in an order of its own. addB() put the right-hand side
in that order, setB() and getB() took it as the order of the equation numbers.
A vector given with setB() went to the wrong equations, and a product of B and X,
such as the energy of a convergence test, was that of two different orders."""
import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

SYSTEMS = [('BandGeneral',), ('SparseSYM',), ('SparseSYM', 2), ('SparseSYM', 3)]
MASSES = 8


@pytest.fixture(autouse=True)
def _clean():
   ops.wipe()
   yield
   ops.wipe()


def _chain(material):
   ops.wipe()
   ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(0, 0.0)
   ops.fix(0, 1)
   ops.uniaxialMaterial(*material)
   for i in range(1, MASSES+1):
      ops.node(i, 0.0)
      ops.element('zeroLength', i, i-1, i, '-mat', 1, '-dir', 1)
   ops.constraints('Plain')
   ops.numberer('Plain')


@pytest.mark.parametrize('system', SYSTEMS)
def test_the_energy_of_the_first_iteration(system):
   """Springs of 400 that yield at 1.6 and go on with 100. A load of 3 in the
   first three moves each by 3/400 in the first iteration, where they carry
   1.6 + 100 (0.0075 - 0.004) = 1.95; the other five carry 1 and are right."""
   _chain(('ElasticBilin', 1, 400.0, 100.0, 0.004))
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.load(3, 2.0)
   ops.load(MASSES, 1.0)
   ops.system(*system)
   ops.test('EnergyIncr', 1e-20, 20)
   ops.algorithm('Newton')
   ops.integrator('LoadControl', 1.0)
   ops.analysis('Static')
   assert ops.analyze(1) == 0
   assert ops.testNorms()[0] == pytest.approx(0.5*3*0.0075*(3.0 - 1.95), rel=1e-9)
   assert ops.nodeDisp(MASSES, 1) == pytest.approx(3*(0.004 + 1.4/100) + 5/400, rel=1e-9)


def _modal(system):
   _chain(('Elastic', 1, 400.0))
   for i in range(1, MASSES+1):
      ops.mass(i, 1.0)
   ops.eigen('-fullGenLapack', 3)
   ops.modalDamping(0.05)
   ops.timeSeries('Trig', 1, 0.0, 100.0, 1.0)
   ops.pattern('Plain', 1, 1)
   ops.load(MASSES, 10.0)
   ops.system(*system)
   ops.test('NormDispIncr', 1e-11, 50)
   ops.algorithm('Newton')
   ops.integrator('Newmark', 0.5, 0.25)
   ops.analysis('Transient')
   response = []
   for _ in range(150):
      assert ops.analyze(1, 0.02) == 0
      response.append(ops.nodeDisp(MASSES, 1))
   return response


@pytest.mark.parametrize('system', SYSTEMS)
def test_modal_damping(system):
   wanted = _modal(('FullGeneral',))
   got = _modal(system)
   peak = max(abs(u) for u in wanted)
   assert max(abs(a-b) for a, b in zip(got, wanted)) < 1e-8*peak
