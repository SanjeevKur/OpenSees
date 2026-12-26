try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import subprocess
import sys

import pytest

# PyLiq1, TzLiq1 and QzLiq1 took the stage of updateMaterialStage from the
# parameter number they registered (always 1), not from the value given, so
# every updateMaterialStage, "-stage 0" included, switched the springs to
# stage 1 (pore-pressure scaling on). A wrong value ended the program.
#
# The checks, with the pore pressure from a time series: "-stage 0" gives the
# same response as no command; "-stage 1" gives a different one; "-stage 0"
# after "-stage 1" goes back to stage 0; "-stage 2" is refused with an error
# and the program goes on. The same stages given through parameter and
# updateParameter (the value then arrives as a double, which Parameter::update
# now marks) give the same responses.

MATERIALS = [
   ('PyLiq1', [2, 100.0, 0.01, 0.3, 0.0, 10.0], 0.1),
   ('TzLiq1', [1, 10.0, 0.001, 0.0], 0.01),
   ('QzLiq1', [1, 100.0, 0.005, 0.0, 0.0, 1.0], 0.05),
]


def _path(amp, n=12):
   pts = []
   for a in (0.3, -0.6, 1.0, -1.0, 0.5, 1.4, -1.4, 0.2):
      start = pts[-1] if pts else 0.0
      pts += [start + (a * amp - start) * i / n for i in range(1, n + 1)]
   return pts


def _run(name, params, amp, stages, by_parameter=False):
   ops.wipe()
   ops.model('basic', '-ndm', 1, '-ndf', 1)
   times = [float(i) for i in range(200)]
   ops.timeSeries('Path', 1, '-time', *times, '-values', *[max(20.0, 100.0 - 0.8 * t) for t in times])
   ops.node(1, 0.0)
   ops.node(2, 0.0)
   ops.fix(1, 1)
   ops.uniaxialMaterial(name, 9, *params, '-timeSeries', 1)
   ops.element('zeroLength', 1, 1, 2, '-mat', 9, '-dir', 1)
   ops.uniaxialMaterial(name, 1, *params, '-timeSeries', 1)
   if by_parameter and stages:
      # the general road: the value arrives as a double
      ops.parameter(1, 'element', 1, 'updateMaterialStage', 9)
      for s in stages:
         ops.updateParameter(1, float(s))
   else:
      for s in stages:
         ops.updateMaterialStage('-material', 9, '-stage', s)
   ops.testUniaxialMaterial(1)
   out = []
   for i, e in enumerate(_path(amp)):
      ops.setTime(float(i))
      ops.setStrain(e)
      out.append(ops.getStress())
   ops.wipe()
   return out


def _same(a, b):
   scale = max(abs(x) for x in a)
   return all(abs(x - y) <= 1e-12 * scale for x, y in zip(a, b))


@pytest.mark.parametrize('name,params,amp', MATERIALS, ids=lambda x: x if isinstance(x, str) else None)
def test_stage_value_is_used(name, params, amp):
   none = _run(name, params, amp, [])
   zero = _run(name, params, amp, [0])
   one = _run(name, params, amp, [1])
   back = _run(name, params, amp, [1, 0])
   assert _same(none, zero)
   assert not _same(zero, one)
   assert _same(none, back)


@pytest.mark.parametrize('name,params,amp', MATERIALS, ids=lambda x: x if isinstance(x, str) else None)
def test_stage_value_by_update_parameter(name, params, amp):
   # parameter + updateParameter give the stage as a double: it must act as
   # updateMaterialStage does, not leave the stage as it was
   none = _run(name, params, amp, [])
   one = _run(name, params, amp, [1])
   assert _same(none, _run(name, params, amp, [0], by_parameter=True))
   assert _same(one, _run(name, params, amp, [1], by_parameter=True))
   assert _same(none, _run(name, params, amp, [1, 0], by_parameter=True))


CHILD = r'''
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
ops.model('basic', '-ndm', 1, '-ndf', 1)
ops.timeSeries('Constant', 1)
ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1)
ops.uniaxialMaterial('PyLiq1', 9, 2, 100.0, 0.01, 0.3, 0.0, 10.0, '-timeSeries', 1)
ops.element('zeroLength', 1, 1, 2, '-mat', 9, '-dir', 1)
try:
   ops.updateMaterialStage('-material', 9, '-stage', 2)
   print('ACCEPTED')
except Exception:
   print('REFUSED')
print('STILL RUNNING')
'''


def test_wrong_stage_is_refused_without_ending_the_program():
   p = subprocess.run([sys.executable, '-c', CHILD], capture_output=True, text=True, timeout=60)
   assert 'REFUSED' in p.stdout and 'STILL RUNNING' in p.stdout, p.stdout + p.stderr
