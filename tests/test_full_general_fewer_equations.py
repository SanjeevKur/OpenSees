"""System FullGeneral when the model gets fewer equations.

The system keeps the space of the larger one, and made its vectors and its matrix
of that size too. An integrator that keeps a load vector and solves twice in a
step (DisplacementControl, ArcLength, MinUnbalDispNorm, HSConstraint) then gave
back a vector of the wrong size: it was refused with a warning, the solution of
another right hand side was used, and analyze returned 0 at a state that is not
in equilibrium. printA gave a matrix of the old size, in the wrong order.

What was right: more equations, the first size again, a new system, LoadControl
with any algorithm but KrylovNewton, and the other systems. BandGeneral is the
oracle, with the closed form of the chain of springs.
"""

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


K = [100.0, 80.0, 60.0, 40.0]          # from the support to the loaded end


def _chain(system):
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   for n in range(1, 6):
      ops.node(n, 0.0)
   ops.fix(1, 1)
   for i, k in enumerate(K, 1):
      ops.uniaxialMaterial('Elastic', i, k)
      ops.element('zeroLength', i, i, i + 1, '-mat', i, '-dir', 1)
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(5, 1.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system(system)
   ops.test('NormDispIncr', 1e-10, 20); ops.algorithm('Newton')
   ops.integrator('LoadControl', 1.0); ops.analysis('Static')
   assert ops.analyze(2) == 0


KINDS = [('LoadControl', 0.5), ('DisplacementControl', 5, 1, 0.01), ('ArcLength', 0.01, 0.0),
         ('MinUnbalDispNorm', 0.5), ('HSConstraint', 0.01, 1.0, 0.0, 1.0)]


@pytest.mark.parametrize('held', [2, 3, 4])
@pytest.mark.parametrize('kind', KINDS, ids=[k[0] for k in KINDS])
def test_a_node_is_fixed(kind, held):
   states = []
   for system in ('FullGeneral', 'BandGeneral'):
      _chain(system)
      ops.fix(held, 1)
      u = [ops.nodeDisp(n, 1) for n in range(1, 6)]
      t = ops.getTime()
      ops.integrator(*kind)
      for _ in range(3):
         assert ops.analyze(1) == 0
         load = ops.getTime() - t
         assert load > 0.0
         want = [0.0]*5                   # the springs beyond the held node
         for n in range(held + 1, 6):
            want[n - 1] = want[n - 2] + load/K[n - 2]
         assert [ops.nodeDisp(n, 1) - u[n - 1] for n in range(1, 6)] == pytest.approx(want, abs=1e-9)
      states.append([ops.getTime()] + [ops.nodeDisp(n, 1) for n in range(1, 6)])
   assert states[0] == pytest.approx(states[1], rel=1e-10, abs=1e-12)


# The step was refused with the test NormUnbalance and accepted out of equilibrium
# with the others. KrylovNewton ended the program, with LoadControl too.
@pytest.mark.parametrize('test', ['NormDispIncr', 'NormUnbalance', 'EnergyIncr'])
@pytest.mark.parametrize('algorithm', ['Linear', 'Newton', 'KrylovNewton'])
@pytest.mark.parametrize('kind', KINDS, ids=[k[0] for k in KINDS])
def test_in_equilibrium_with_every_algorithm(kind, algorithm, test):
   _chain('FullGeneral')
   ops.test(test, 1e-10, 20); ops.algorithm(algorithm)
   assert ops.analyze(1) == 0             # the algorithm has seen the larger system
   before = ops.getTime()
   ops.fix(3, 1); ops.integrator(*kind)
   assert ops.analyze(2) == 0
   assert ops.getTime() > before
   ops.reactions()
   assert [ops.nodeReaction(n, 1) for n in (2, 4, 5)] == pytest.approx([0.0]*3, abs=1e-8)


def test_the_matrix_has_the_size_of_the_system():
   _chain('FullGeneral')
   assert len(ops.printA('-ret')) == 16
   ops.fix(3, 1); ops.integrator('LoadControl', 0.5)
   assert ops.analyze(1) == 0
   # nodes 2, 4 and 5 are free, and only the last two are coupled
   a = ops.printA('-ret')
   assert len(a) == 9
   assert sorted(a[0::4]) == pytest.approx(sorted([K[0] + K[1], K[2] + K[3], K[3]]))
   assert sum(a) - sum(a[0::4]) == pytest.approx(-2.0*K[3])
   assert a[1:4] + a[5:8] != [0.0]*6


def test_fewer_and_more_again():
   _chain('FullGeneral')
   for change in (lambda: ops.fix(3, 1), lambda: ops.remove('sp', 3, 1), lambda: ops.fix(4, 1)):
      change()
      ops.integrator('DisplacementControl', 5, 1, 0.01)
      u = ops.nodeDisp(5, 1)
      assert ops.analyze(3) == 0
      assert ops.nodeDisp(5, 1) - u == pytest.approx(0.03, abs=1e-10)
      # in equilibrium: the last spring carries the load
      assert K[3]*(ops.nodeDisp(5, 1) - ops.nodeDisp(4, 1)) == pytest.approx(ops.getTime(), abs=1e-8)
