"""Run by test_eigenvectors_not_computed.py, in a program of its own."""

import sys

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

case, folder = sys.argv[1], sys.argv[2]
ops.wipe()
ops.model('basic', '-ndm', 2, '-ndf', 2)
ops.node(1, 0.0, 0.0)
ops.node(2, 1000.0, 0.0)
ops.fix(1, 1, 1)
ops.fix(2, 0, 1)
ops.uniaxialMaterial('Elastic', 1, 200.0)
ops.element('Truss', 1, 1, 2, 100.0, 1)
ops.timeSeries('Linear', 1)
ops.pattern('Plain', 1, 1)
ops.load(2, 10.0, 0.0)
ops.constraints('Plain')
ops.numberer('Plain')
ops.system('BandGeneral')
ops.test('NormDispIncr', 1e-12, 10)
ops.algorithm('Newton')
ops.integrator('LoadControl', 0.1)
ops.analysis('Static')
if case == 'nodeEigenvector':
   try:
      ops.nodeEigenvector(2, 1)
   except Exception:
      print('refused')
else:
   ops.recorder('Node', '-file', folder + '/out.txt', '-node', 2, '-dof', 1, case)
for i in range(3):
   assert ops.analyze(1) == 0
print('reached the end, %.6f' % ops.getTime())
ops.wipe()
