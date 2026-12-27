from math import exp, sin

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# One frame as people model it, with everything at once that the transformation
# handler has to carry through an analysis: two storeys and two bays, reinforced
# concrete columns with fibre sections and P-Delta, the nodes of a floor tied by
# equalDOF, and the first column on a rigid link from a support node which is
# itself held in some dofs only. Gravity, then
#   - a cyclic push with DisplacementControl at a tied node, which has no
#     equation of its own; also with steps that fail and are repeated in parts,
#   - the same with KrylovNewton,
#   - an earthquake.
# The Lagrange handler solves the same constraints another way, with equations
# for them: the two must give the same load factors and displacements, and the
# ties must hold exactly.

COLUMNS = ['dispBeamColumn', 'forceBeamColumn']
BASES = {'pinned': (1, 1, 0), 'roller': (0, 1, 0), 'fixed': (1, 1, 1)}
TRANSFORMATION, LAGRANGE = ('Transformation',), ('Lagrange',)
FLOORS, LINES = (0, 1, 2), (0, 1, 2)
ROOF = 23   # tied to 21


def node(floor, line):
   return 10 * floor + line + 1


def solution(handler):
   ops.constraints(*handler)
   ops.numberer('RCM')
   ops.system('UmfPack')
   ops.test('NormDispIncr', 1e-9, 40, 0)
   ops.algorithm('Newton')


def frame(column, base, handler):
   ops.wipe()
   ops.model('basic', '-ndm', 2, '-ndf', 3)
   for floor in FLOORS:
      for line in LINES:
         ops.node(node(floor, line), 5.0 * line, 3.2 * floor)

   # the support under the first column, with springs along and about it
   ops.node(99, -0.4, -0.2)
   ops.fix(99, *base)
   ops.rigidLink('beam', 99, 1)
   ops.node(98, -0.4, -0.2)
   ops.fix(98, 1, 1, 1)
   ops.uniaxialMaterial('Elastic', 9, 2e5)
   ops.element('zeroLength', 900, 98, 99, '-mat', 9, 9, '-dir', 1, 6)
   ops.fix(2, 1, 1, 1)
   ops.fix(3, 1, 1, 1)

   ops.uniaxialMaterial('Concrete02', 1, -35e3, -0.0025, -7e3, -0.008, 0.1, 3e3, 2e6)
   ops.uniaxialMaterial('Steel02', 2, 450e3, 2e8, 0.01, 18, 0.925, 0.15)
   ops.section('Fiber', 1)
   ops.patch('rect', 1, 12, 1, -0.2, -0.2, 0.2, 0.2)
   ops.layer('straight', 2, 3, 5e-4, -0.16, -0.16, -0.16, 0.16)
   ops.layer('straight', 2, 3, 5e-4, 0.16, -0.16, 0.16, 0.16)
   ops.beamIntegration('Lobatto', 1, 1, 5)
   ops.geomTransf('PDelta', 1)
   ops.geomTransf('Linear', 2)

   tag = 0
   for floor in FLOORS[:-1]:
      for line in LINES:
         tag += 1
         ops.element(column, tag, node(floor, line), node(floor + 1, line), 1, 1)
   for floor in FLOORS[1:]:
      for line in LINES[:-1]:
         tag += 1
         ops.element('elasticBeamColumn', tag, node(floor, line), node(floor, line + 1), 0.2, 3e7, 2e-3, 2)
      ops.equalDOF(node(floor, 0), node(floor, 1), 1)
      ops.equalDOF(node(floor, 0), node(floor, 2), 1)
      for line in LINES:
         ops.mass(node(floor, line), 12.0, 12.0, 0.0)

   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   for floor in FLOORS[1:]:
      for line in LINES:
         ops.load(node(floor, line), 0.0, -150.0, 0.0)
   solution(handler)
   ops.integrator('LoadControl', 0.1)
   ops.analysis('Static', '-noWarnings')
   assert ops.analyze(10) == 0
   ops.loadConst('-time', 0.0)


def broken_tie():
   # the largest violation of the rigid link and of the floors
   turn = ops.nodeDisp(99, 3)
   gaps = [ops.nodeDisp(1, 1) - ops.nodeDisp(99, 1) + 0.2 * turn,
           ops.nodeDisp(1, 2) - ops.nodeDisp(99, 2) - 0.4 * turn,
           ops.nodeDisp(1, 3) - turn]
   gaps += [ops.nodeDisp(node(floor, line), 1) - ops.nodeDisp(node(floor, 0), 1)
            for floor in FLOORS[1:] for line in LINES[1:]]
   return max(map(abs, gaps))


def push(column, base, handler, algorithm, failing_steps):
   frame(column, base, handler)
   ops.timeSeries('Linear', 2)
   ops.pattern('Plain', 2, 2)
   ops.load(21, 2.0, 0.0, 0.0)
   ops.load(12, 1.0, 0.0, 0.0)
   ops.algorithm(algorithm)
   factors, gap = [], 0.0
   for target, steps in ((0.06, 24), (-0.05, 44), (0.02, 28)):
      step = (target - ops.nodeDisp(ROOF, 1)) / steps
      for k in range(steps):
         goal = ops.nodeDisp(ROOF, 1) + step
         if failing_steps and k % 6 == 5:
            ops.test('NormDispIncr', 1e-30, 2, 0)
            ops.integrator('DisplacementControl', ROOF, 1, step)
            assert ops.analyze(1) != 0
            ops.test('NormDispIncr', 1e-9, 40, 0)
            ops.integrator('DisplacementControl', ROOF, 1, step / 4)
            assert ops.analyze(4) == 0
         else:
            ops.integrator('DisplacementControl', ROOF, 1, step)
            assert ops.analyze(1) == 0
         assert ops.nodeDisp(ROOF, 1) == pytest.approx(goal, abs=1e-7)
         factors.append(ops.getTime())
         gap = max(gap, broken_tie())
   ops.wipe()
   return factors, gap


def shake(column, base, handler):
   frame(column, base, handler)
   ops.wipeAnalysis()
   ops.rayleigh(0.5, 0.0, 0.0, 0.0006)
   record = [2.5 * sin(0.08 * i) * exp(-0.002 * i) + 1.5 * sin(0.19 * i) for i in range(400)]
   ops.timeSeries('Path', 3, '-dt', 0.01, '-values', *record)
   ops.pattern('UniformExcitation', 3, 1, '-accel', 3)
   solution(handler)
   ops.integrator('Newmark', 0.5, 0.25)
   ops.analysis('Transient', '-noWarnings')
   displacements, gap = [], 0.0
   for _ in range(300):
      assert ops.analyze(1, 0.01) == 0
      displacements.append(ops.nodeDisp(ROOF, 1))
      gap = max(gap, broken_tie())
   ops.wipe()
   return displacements, gap


def same(one, other, tolerance):
   peak = max(map(abs, other[0]))
   assert one[0] == pytest.approx(other[0], abs=tolerance * peak)
   assert one[1] < 1e-15    # m and rad, the displacements are 0.01 to 0.1
   assert other[1] < 1e-15


@pytest.mark.parametrize('failing_steps', [False, True])
@pytest.mark.parametrize('base', BASES)
@pytest.mark.parametrize('column', COLUMNS)
def test_cyclic_push_at_a_tied_node(column, base, failing_steps):
   case = (column, BASES[base])
   same(push(*case, TRANSFORMATION, 'Newton', failing_steps), push(*case, LAGRANGE, 'Newton', failing_steps), 1e-7)


# within the tolerance of the convergence test the two agree to 2e-6 of the peak
@pytest.mark.parametrize('base', BASES)
@pytest.mark.parametrize('column', COLUMNS)
def test_cyclic_push_with_krylov_newton(column, base):
   case = (column, BASES[base])
   same(push(*case, TRANSFORMATION, 'KrylovNewton', False), push(*case, LAGRANGE, 'KrylovNewton', False), 2e-5)


@pytest.mark.parametrize('base', BASES)
@pytest.mark.parametrize('column', COLUMNS)
def test_earthquake(column, base):
   case = (column, BASES[base])
   same(shake(*case, TRANSFORMATION), shake(*case, LAGRANGE), 1e-8)
