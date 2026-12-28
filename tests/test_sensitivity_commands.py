"""sensSectionForce, sensNodeDisp, sensNodeVel, sensNodeAccel: the value, and numbers that do not exist.

Two equal parts share a load. The force of one is half of it, and the derivative of that force by the
modulus E of the part is force/(2E). In Python sensSectionForce gives a list, from the asked force to
the last one of the section. Set OPENSEES_TCL to test the Tcl executable too.
"""

import os
import subprocess

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

E, A, I, L = 100.0, 20.0, 2.0, 10.0
AXIAL, SIDE = 6.0, 4.0
E_TAG = 7


@pytest.fixture(autouse=True)
def clean_domain():
   ops.wipe()
   yield
   ops.wipe()


def _analyze():
   ops.pattern('Plain', 1, 1)
   ops.load(2, AXIAL, SIDE, 0.0)
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.test('NormUnbalance', 1.0e-10, 20)
   ops.algorithm('Newton')
   ops.integrator('LoadControl', 1.0)
   ops.analysis('Static', '-noWarnings')
   ops.parameter(E_TAG, 'element', 1, 'E')
   ops.sensitivityAlgorithm('-computeAtEachStep')
   assert ops.analyze(1) == 0


def _beams():
   ops.model('basic', '-ndm', 2, '-ndf', 3)
   for tag, fixity in ((1, (1, 1, 1)), (2, (0, 0, 1)), (3, (1, 1, 1))):
      ops.node(tag, (tag - 1) * L, 0.0)
      ops.fix(tag, *fixity)
   ops.geomTransf('Linear', 1)
   ops.timeSeries('Linear', 1)
   for tag in (1, 2):
      ops.section('Elastic', tag, E, A, I)
      ops.beamIntegration('Lobatto', tag, tag, 3)
      ops.element('forceBeamColumn', tag, tag, tag + 1, 1, tag)
   _analyze()


def test_section_force_of_a_beam():
   _beams()
   for section in (1, 3):
      axial, moment = ops.sectionForce(1, section, 1), ops.sectionForce(1, section, 2)
      assert abs(axial) == pytest.approx(AXIAL / 2.0)
      assert abs(moment) == pytest.approx(SIDE / 2.0 * L / 2.0)
      expected = [axial / (2.0 * E), moment / (2.0 * E)]
      assert ops.sensSectionForce(1, section, 1, E_TAG) == pytest.approx(expected)
      assert ops.sensSectionForce(1, section, 2, E_TAG) == pytest.approx(expected[1:])


@pytest.mark.parametrize('dof', [-3, 0, 3, 4, 5000000])
def test_section_force_of_a_dof_that_does_not_exist(dof):
   _beams()
   assert ops.sensSectionForce(1, 1, dof, E_TAG) == [0.0]


@pytest.mark.parametrize('command', ['sensNodeDisp', 'sensNodeVel', 'sensNodeAccel'])
@pytest.mark.parametrize('dof', [-3, 0, 4, 5000000])
def test_node_with_a_dof_that_does_not_exist(dof, command):
   ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0)
   ops.node(2, 0.0)
   ops.fix(1, 1)
   ops.mass(2, 1.0)
   ops.uniaxialMaterial('Elastic', 1, E)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.load(2, AXIAL)
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.test('NormUnbalance', 1.0e-10, 20)
   ops.algorithm('Newton')
   ops.integrator('Newmark', 0.5, 0.25)
   ops.analysis('Transient', '-noWarnings')
   ops.parameter(E_TAG, 'element', 1, 'E')
   ops.sensitivityAlgorithm('-computeAtEachStep')
   assert ops.analyze(3, 0.1) == 0
   assert getattr(ops, command)(2, 1, E_TAG) != 0.0
   assert getattr(ops, command)(2, dof, E_TAG) == 0.0


@pytest.mark.parametrize('arguments', [(1, 1, 1, 99), (1, 1, 99)])
def test_parameter_that_does_not_exist(arguments):
   _beams()
   with pytest.raises(Exception):
      ops.sensSectionForce(*arguments)
   axial = ops.sectionForce(1, 1, 1)
   assert ops.sensSectionForce(1, 1, 1, E_TAG)[0] == pytest.approx(axial / (2.0 * E))


def test_tcl(tmp_path):
   executable = os.environ.get('OPENSEES_TCL')
   if not executable:
      pytest.skip('set OPENSEES_TCL to test the Tcl executable')
   script = tmp_path / 'sensitivity.tcl'
   script.write_text(f"""
model basic -ndm 2 -ndf 3
node 1 0 0; node 2 {L} 0; node 3 {2 * L} 0
fix 1 1 1 1; fix 2 0 0 1; fix 3 1 1 1
geomTransf Linear 1
foreach tag {{1 2}} {{
   section Elastic $tag {E} {A} {I}
   element forceBeamColumn $tag $tag [expr $tag+1] 3 $tag 1 -integration Lobatto
}}
pattern Plain 1 Linear {{load 2 {AXIAL} {SIDE} 0}}
constraints Plain; numberer Plain; system FullGeneral; test NormUnbalance 1e-10 20
algorithm Newton; integrator LoadControl 1.0; analysis Static
parameter {E_TAG} element 1 E
reliability
sensitivityIntegrator -static
sensitivityAlgorithm -computeAtEachStep
if {{[analyze 1] != 0}} {{error failed}}
foreach dof {{1 2 0 3 5000000}} {{puts "dof $dof [sensSectionForce 1 1 $dof {E_TAG}]"}}
puts "unknown [catch {{sensSectionForce 1 1 1 99}}]"
puts "node [sensNodeDisp 2 5000000 {E_TAG}]"
puts "forces [sectionForce 1 1 1] [sectionForce 1 1 2]"
""")
   run = subprocess.run([executable, str(script)], capture_output=True, text=True, cwd=tmp_path)
   assert run.returncode == 0, run.stderr[-500:]
   words = [line.split() for line in (run.stdout + run.stderr).splitlines()]
   value = {tuple(w[:2]) if w[0] == 'dof' else w[0]: w[1:] for w in words if w}
   axial, moment = map(float, value['forces'])
   assert float(value['dof', '1'][-1]) == pytest.approx(axial / (2.0 * E))
   assert float(value['dof', '2'][-1]) == pytest.approx(moment / (2.0 * E))
   assert [float(value['dof', d][-1]) for d in ('0', '3', '5000000')] == [0.0] * 3
   assert value['unknown'] == ['1']
   assert float(value['node'][0]) == 0.0
