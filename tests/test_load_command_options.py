"""load nodeTag *forces <-const> <-pattern tag>

The Python command took every argument after the node tag as a force, so that both
options were refused ("invalid load vector"). In Tcl they work.
"""

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


@pytest.fixture(autouse=True)
def model():
   # two springs of stiffness 1 at node 2: the displacements are the loads
   ops.wipe()
   ops.model('basic', '-ndm', 2, '-ndf', 2)
   ops.node(1, 0.0, 0.0)
   ops.node(2, 0.0, 0.0)
   ops.fix(1, 1, 1)
   ops.uniaxialMaterial('Elastic', 1, 1.0)
   for i in (1, 2):
      ops.element('zeroLength', i, 1, 2, '-mat', 1, '-dir', i)
   ops.timeSeries('Linear', 1)
   ops.timeSeries('Linear', 2, '-factor', 10.0)
   ops.pattern('Plain', 1, 1)
   ops.pattern('Plain', 2, 2)
   yield
   ops.wipe()


def _displacements():
   # at the load factor 0.5
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.algorithm('Linear')
   ops.integrator('LoadControl', 0.5)
   ops.analysis('Static')
   assert ops.analyze(1) == 0
   return [ops.nodeDisp(2, 1), ops.nodeDisp(2, 2)]


@pytest.mark.parametrize('arguments, expected', [
   ((3.0, -4), [15.0, -20.0]),
   ((3.0, -4, '-const'), [3.0, -4.0]),
   ((3.0, -4, '-pattern', 1), [1.5, -2.0]),
   ((3.0, -4, '-const', '-pattern', 1), [3.0, -4.0]),
   ((3.0, -4, '-pattern', 1, '-const'), [3.0, -4.0]),
], ids=str)
def test_options(arguments, expected):
   ops.load(2, *arguments)
   assert _displacements() == pytest.approx(expected, rel=1e-12)


@pytest.mark.parametrize('arguments', [
   (), ('-const',), (3.0, 'x'), (3.0, 'x', 4.0), (3.0, 4.0, '-konst'), (3.0, 4.0, '-pattern'),
   (3.0, 4.0, '-pattern', 'x'), (3.0, 4.0, '-pattern', 7), (3.0, 4.0, '-const', 5.0),
], ids=str)
def test_refused(arguments):
   with pytest.raises(Exception):
      ops.load(2, *arguments)
   ops.load(2, 1.0, 2.0)
   assert _displacements() == pytest.approx([5.0, 10.0], rel=1e-12)
