"""The mass of TriSurfaceLoad (its last argument, a density per area) in a
transient analysis.

The element subtracted its inertia force instead of adding it, took the
acceleration of the last accepted step instead of the trial one, and of node i
component i alone; with six degrees of freedom per node it read beyond the end
of a vector of nine. Newton did not converge and Linear grew without bound. A
ground motion did not load the mass at all, mass-proportional damping was in the
matrix but not in the forces, and the area was known only after the first
resisting force, so that an eigenvalue analysis before it saw no mass.

The element is a lumped mass of rhoH*area/3 at each of its nodes: the oracles
are the closed form of one mass on a spring, and the same mass given to the
nodes, which must give the same history.
"""

import math
import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


RHO_H, AREA, K = 0.6, 0.5, 100.0
M = RHO_H*AREA/3
W = math.sqrt(K/M)
PERIOD = 2*math.pi/W


def _model(kind, ndf=3):
   ops.wipe(); ops.model('basic', '-ndm', 3, '-ndf', ndf)
   ops.uniaxialMaterial('Elastic', 1, K)
   for i, (x, y) in enumerate(((0.0, 0.0), (1.0, 0.0), (0.0, 1.0)), 1):
      ops.node(i, x, y, 0.0); ops.node(10 + i, x, y, 0.0)
      ops.fix(10 + i, *[1]*ndf)
      if ndf == 6:
         ops.fix(i, 0, 0, 0, 1, 1, 1)
      ops.element('zeroLength', i, 10 + i, i, '-mat', 1, 1, 1, '-dir', 1, 2, 3)
      if kind == 'nodes':
         ops.mass(i, *([M]*3 + [0.0]*(ndf - 3)))
   if kind == 'surface':
      ops.element('TriSurfaceLoad', 9, 1, 2, 3, 0.0, RHO_H)


def _analysis(algorithm='Newton'):
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-11, 25); ops.algorithm(algorithm)
   ops.integrator('Newmark', 0.5, 0.25); ops.analysis('Transient')


def _history(steps=100, dt=PERIOD/100):
   history = []
   for _ in range(steps):
      assert ops.analyze(1, dt) == 0
      history.append([ops.nodeDisp(i, d) for i in (1, 2, 3) for d in (1, 2, 3)])
   return history


def _same(one, other, size):
   return max(abs(a - b) for p, q in zip(one, other) for a, b in zip(p, q)) <= 1e-8*size


def _start():
   """Another displacement at every node and in every direction."""
   for i in (1, 2, 3):
      for d in (1, 2, 3):
         u = 0.1*i + 0.03*d
         ops.setNodeDisp(i, d, u, '-commit'); ops.setNodeAccel(i, d, -W*W*u, '-commit')


@pytest.mark.parametrize('ndf', [3, 6])
@pytest.mark.parametrize('algorithm', ['Newton', 'Linear'])
@pytest.mark.parametrize('damping', [0.0, 0.05])
def test_free_vibration(ndf, algorithm, damping):
   runs = []
   for kind in ('nodes', 'surface'):
      _model(kind, ndf); _start()
      if damping:
         ops.rayleigh(2*damping*W, 0.0, 0.0, 0.0)
      _analysis(algorithm)
      runs.append(_history())
   assert _same(runs[0], runs[1], 0.4)
   if not damping:
      for s, u in enumerate(runs[1], 1):
         assert u[0] == pytest.approx(0.13*math.cos(2*math.pi*s/100), abs=0.13*3e-3)


@pytest.mark.parametrize('ndf', [3, 6])
@pytest.mark.parametrize('direction', [1, 2, 3])
def test_ground_motion_loads_the_mass(ndf, direction):
   runs = []
   for kind in ('nodes', 'surface'):
      _model(kind, ndf)
      ops.timeSeries('Constant', 1)
      ops.pattern('UniformExcitation', 1, direction, '-accel', 1)
      _analysis()
      runs.append(_history())
   peak = 2/W**2
   assert _same(runs[0], runs[1], peak)
   assert min(u[direction - 1] for u in runs[1]) == pytest.approx(-peak, rel=1e-2)


@pytest.mark.parametrize('ndf', [3, 6])
def test_eigenvalues_before_an_analysis(ndf):
   _model('surface', ndf)
   assert ops.eigen('-fullGenLapack', 9) == pytest.approx([W*W]*9, rel=1e-9)


def test_the_pressure_is_unchanged():
   """With no mass the element is the pressure alone: p*area/3 at each node."""
   _model('nothing')
   ops.element('TriSurfaceLoad', 9, 1, 2, 3, 6.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-12, 10); ops.algorithm('Newton')
   ops.integrator('LoadControl', 1.0); ops.analysis('Static')
   assert ops.analyze(1) == 0
   for i in (1, 2, 3):
      assert ops.nodeDisp(i) == pytest.approx([0.0, 0.0, 6.0*AREA/3/K], abs=1e-12)
