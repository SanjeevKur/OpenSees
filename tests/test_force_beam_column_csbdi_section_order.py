"""forceBeamColumnCSBDI: the order of the forces in the section must not matter.

A beam-column with end moments and compression, after a fixed number of iterations: the
displacements have to be the same for every order in the section, also before convergence.
"""

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


L, STEPS = 10.0, 4
STIFFNESS = {'P': 2.0e5, 'Mz': 2.0e4, 'Vy': 1.6e3, 'My': 1.0e4, 'Vz': 3.2e3, 'T': 1.0e4}
YIELD = {'Mz': 4.0, 'My': 2.0}
NEIGHBOURS = {2: ['P', 'Mz', 'Vy'], 3: ['P', 'Mz', 'Vy', 'My', 'Vz', 'T']}
ORDERS = [
   (2, ['Mz', 'P', 'Vy']),
   (3, ['P', 'Mz', 'My', 'T', 'Vy', 'Vz']),   # Fiber section in an Aggregator with Vy and Vz
   (3, ['Vz', 'My', 'Vy', 'Mz', 'P', 'T']),
   (3, ['P', 'Mz', 'Vy', 'Vz', 'T', 'My']),
   (2, ['P', 'Vy', 'Mz']),
]


@pytest.fixture(autouse=True)
def clean_domain():
   ops.wipe()
   yield
   ops.wipe()


def _displacements(ndm, order):
   ops.wipe()
   if ndm == 2:
      ops.model('basic', '-ndm', 2, '-ndf', 3)
      ops.node(1, 0.0, 0.0)
      ops.node(2, L, 0.0)
      ops.fix(1, 1, 1, 0)
      ops.fix(2, 0, 1, 0)
      ops.geomTransf('Linear', 1)
      loads = [(0.0, 0.0, 3.0), (-400.0, 0.0, -7.0)]
   else:
      ops.model('basic', '-ndm', 3, '-ndf', 6)
      ops.node(1, 0.0, 0.0, 0.0)
      ops.node(2, L, 0.0, 0.0)
      ops.fix(1, 1, 1, 1, 1, 0, 0)
      ops.fix(2, 0, 1, 1, 0, 0, 0)
      ops.geomTransf('Linear', 1, 0.0, 0.0, 1.0)
      loads = [(0.0, 0.0, 0.0, 0.0, 2.0, 3.0), (-400.0, 0.0, 0.0, 1.0, 4.0, -7.0)]
   for tag, name in enumerate(order, 1):
      if name in YIELD:
         ops.uniaxialMaterial('Steel02', tag, YIELD[name], STIFFNESS[name], 0.1, 5.0, 0.9, 0.15)
      else:
         ops.uniaxialMaterial('Elastic', tag, STIFFNESS[name])
   ops.section('Aggregator', 1, *[x for tag_name in enumerate(order, 1) for x in tag_name])
   ops.beamIntegration('Legendre', 1, 1, 5)
   # one iteration in the element: more of them hide a wrong tangent, and so does a linear
   # section, because the element solves the section equations twice in an iteration
   ops.element('forceBeamColumnCSBDI', 1, 1, 2, 1, 1, '-iter', 1, 1.0e-12)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   for node, load in enumerate(loads, 1):
      ops.load(node, *load)
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.test('FixedNumIter', 2)
   ops.algorithm('Newton')
   ops.integrator('LoadControl', 1.0 / STEPS)
   ops.analysis('Static', '-noWarnings')
   assert ops.analyze(STEPS) == 0
   return ops.nodeDisp(1) + ops.nodeDisp(2)


@pytest.mark.parametrize('ndm, order', ORDERS, ids=['-'.join(order) for _, order in ORDERS])
def test_the_order_does_not_matter(ndm, order):
   expected = _displacements(ndm, NEIGHBOURS[ndm])
   assert max(map(abs, expected)) > 0.0
   assert _displacements(ndm, order) == pytest.approx(expected, rel=1.0e-9, abs=1.0e-14)
