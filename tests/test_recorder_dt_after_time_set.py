import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# A recorder with -dT records when the time reaches the next due time, then
# sets the next due time one interval on. When the domain's clock was set back
# (loadConst -time 0 between gravity and the main analysis, setTime, reset)
# the recorder waited for the old due time, so a whole stage could pass
# without a row. Now the domain tells the recorders the clock was set and
# they start their interval again at the new time.
#
# The check: a truss, recorders with -dT 0.1, ten load steps of 0.1 (times
# 0.1 ... 1.0), the clock set back to 0, ten more steps: twenty rows, the
# times of both stages.

STAGE = [round(0.1 * k, 10) for k in range(1, 11)]


def _run(folder, how):
   ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
   ops.node(1, 0.0, 0.0); ops.node(2, 1000.0, 0.0); ops.fix(1, 1, 1); ops.fix(2, 0, 1)
   ops.uniaxialMaterial('Elastic', 1, 200.0); ops.element('Truss', 1, 1, 2, 100.0, 1)
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(2, 10.0, 0.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('BandGeneral')
   ops.test('NormDispIncr', 1e-12, 10); ops.algorithm('Newton'); ops.integrator('LoadControl', 0.1)
   ops.analysis('Static')
   files = {}
   for kind in ('Node', 'Element'):
      files[kind] = str(folder / (kind + '.out'))
      if kind == 'Node':
         ops.recorder(kind, '-file', files[kind], '-time', '-dT', 0.1, '-node', 2, '-dof', 1, 'disp')
      else:
         ops.recorder(kind, '-file', files[kind], '-time', '-dT', 0.1, '-ele', 1, 'axialForce')
   assert ops.analyze(10) == 0
   if how == 'loadConst':
      ops.loadConst('-time', 0.0)
   elif how == 'setTime':
      ops.setTime(0.0)
   else:
      ops.reset()
   assert ops.analyze(10) == 0
   ops.wipe()
   return {k: [float(line.split()[0]) for line in open(f) if line.strip()] for k, f in files.items()}


@pytest.mark.parametrize('how', ['loadConst', 'setTime', 'reset'])
def test_both_stages_recorded(how, tmp_path):
   times = _run(tmp_path, how)
   for kind, t in times.items():
      assert t == pytest.approx(STAGE + STAGE, abs=1e-9), kind
