try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# Parameter::update marks which field of Information carries the value
# (theType: IntType for an integer update, DoubleType for a double one).
# ManzariDafalias reads that mark for pressureDependentElastic (responseID 10):
# (info.theType == IntType) ? theInt : theDouble. Before the mark was set the
# type was unknown, so it read theDouble; through updateParameter (a double)
# it still reads theDouble. The response must therefore be what it was: 0.0
# equals no command, 1.0 differs.

CUBE = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]


def _run(value):
   ops.wipe()
   ops.model('basic', '-ndm', 3, '-ndf', 3)
   for i, (x, y, z) in enumerate(CUBE, 1):
      ops.node(i, float(x), float(y), float(z))
      ops.fix(i, 1 if x == 0 else 0, 1 if y == 0 else 0, 1 if z == 0 else 0)
   ops.nDMaterial('ManzariDafalias', 1, 125.0, 0.05, 0.8, 1.25, 0.712, 0.019, 0.934, 0.7, 100.0, 0.01, 7.05,
                  0.968, 1.1, 0.704, 3.5, 4.0, 600.0, 1.42)
   ops.element('stdBrick', 1, 1, 2, 3, 4, 5, 6, 7, 8, 1)
   ops.updateMaterialStage('-material', 1, '-stage', 0)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   for i, (x, y, z) in enumerate(CUBE, 1):          # confinement 100 all round
      ops.load(i, -25.0 if x == 1 else 0.0, -25.0 if y == 1 else 0.0, -25.0 if z == 1 else 0.0)
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-10, 50)
   ops.algorithm('Newton')
   ops.integrator('LoadControl', 0.1)
   ops.analysis('Static')
   assert ops.analyze(10) == 0
   ops.loadConst('-time', 0.0)
   if value is not None:
      ops.parameter(1, 'element', 1, 'pressureDependentElastic', 1)
      ops.updateParameter(1, value)
   ops.timeSeries('Linear', 2)
   ops.pattern('Plain', 2, 2)
   for i in (5, 6, 7, 8):
      ops.load(i, 0.0, 0.0, -5.0)
   ops.integrator('LoadControl', 0.1)
   assert ops.analyze(10) == 0
   d = ops.nodeDisp(7, 3)
   ops.wipe()
   return d


def test_pressure_dependent_elastic_by_update_parameter():
   none = _run(None)
   assert _run(0.0) == none
   assert _run(1.0) != none
