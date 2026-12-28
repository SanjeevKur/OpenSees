"""forceBeamColumn in 3d: an element load in local z acts like the same load in y.

A load that varies along the element gave the section shear Vz with a wrong
sign in one term: with a section that deforms in shear the deflection was wrong
in z and right in y. The derivative of the end shears of a uniform load in z had
a term that does not belong there.

The model is a cantilever with the same stiffness in both directions.
"""

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


L, E, G, A, I = 2.0, 2.0e8, 5.0e5, 0.02, 1.0e-4


def cantilever(load, direction, element='forceBeamColumn'):
   ops.wipe()
   ops.model('basic', '-ndm', 3, '-ndf', 6)
   ops.node(1, 0.0, 0.0, 0.0)
   ops.node(2, L, 0.0, 0.0)
   ops.fix(1, 1, 1, 1, 1, 1, 1)
   ops.section('Elastic', 1, E, A, I, I, G, 1.0e-4, 5.0/6.0, 5.0/6.0)
   ops.geomTransf('Linear', 1, 0.0, 0.0, 1.0)
   ops.beamIntegration('Legendre', 1, 1, 5)
   ops.element(element, 1, 1, 2, 1, 1)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   if load == 'uniform':
      w = [-10.0, 0.0, 0.0]
   elif load == 'varying over the length':
      w = [-10.0, 0.0, 0.0, 0.0, 1.0, -20.0, 0.0, 0.0]
   else:
      w = [-10.0, 0.0, 0.0, 0.2, 0.7, -20.0, 0.0, 0.0]
   if direction == 'z':
      w[0:2] = w[1::-1]
      if len(w) > 3:
         w[5:7] = w[6:4:-1]
   ops.eleLoad('-ele', 1, '-type', '-beamUniform', *w)
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('BandGeneral')
   ops.test('NormUnbalance', 1.0e-9, 20, 0)
   ops.algorithm('Newton')
   ops.integrator('LoadControl', 1.0)
   ops.analysis('Static')


@pytest.mark.parametrize('element', ['forceBeamColumn', 'forceBeamColumnThermal'])
@pytest.mark.parametrize('load', ['uniform', 'varying', 'varying over the length'])
def test_deflection(load, element):
   tip = {}
   for direction, dof in (('y', 2), ('z', 3)):
      cantilever(load, direction, element)
      assert ops.analyze(1) == 0
      tip[direction] = ops.nodeDisp(2, dof)
      ops.wipe()
   # the shear part, integral of V / (kappa G A), alone is M(0) / (kappa G A)
   if load == 'uniform':
      m, bending = -10.0*L*L/2.0, -10.0*L**4/(8.0*E*I)
      assert tip['y'] == pytest.approx(bending + m/(5.0/6.0*G*A), rel=1e-6)
   elif load == 'varying over the length':
      # the uniform part 10 and the part that grows from 0 to 10
      m = -10.0*L*L/2.0 - 10.0*L*L/3.0
      bending = -(10.0/8.0 + 10.0*11.0/120.0)*L**4/(E*I)
      assert tip['y'] == pytest.approx(bending + m/(5.0/6.0*G*A), rel=1e-6)
   assert tip['z'] == pytest.approx(tip['y'], rel=1e-9)


def test_sensitivity_of_a_uniform_load():
   result = {}
   for direction, dof in (('y', 2), ('z', 3)):
      cantilever('uniform', direction)
      ops.parameter(1, 'element', 1, 'E')
      ops.sensitivityAlgorithm('-computeAtEachStep')
      assert ops.analyze(1) == 0
      result[direction] = ops.sensNodeDisp(2, dof, 1)
      ops.wipe()
   assert result['y'] == pytest.approx(10.0*L**4/(8.0*E*I)/E, rel=1e-6)
   assert result['z'] == pytest.approx(result['y'], rel=1e-9)
