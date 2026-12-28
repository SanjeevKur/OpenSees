"""A restore updates the elements with the restored domain the active one.

Domain::recvSelf ends by updating every element, but it did not make the
domain the active one as Domain::update() does. A material that reads the
time from the active domain (the time-dependent concretes, CreepShrinkageACI209)
read a time of 0 in a program whose first update had not yet happened, so
the restore's update was, for the material, an evaluation at another time:
TDConcrete counted it as an iteration of a new step, and the first step
after a restore did not advance its shrinkage and creep (its force was that
of the step before).

The check: CreepShrinkageACI209 refuses a negative time while creep is on,
and says so. A model saved at time -100 and restored with creep on must
have the material evaluated at -100 during the restore, so the message must
appear, and the restore fails, since an element refused its state; at a time
of 0 nothing was said. With creep off the same restore is right.
"""

import subprocess
import sys

CHILD = r'''
import sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
mode, folder = sys.argv[1], sys.argv[2]
def model():
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 1.0); ops.fix(1, 1)
   ops.uniaxialMaterial('Elastic', 2, 1000.0)
   ops.uniaxialMaterial('CreepShrinkageACI209', 1, 2, 28.0, -600e-6, 35.0, 28.0, 1.6, 0.6, 10.0, 0.0)
   ops.element('truss', 1, 1, 2, 1.0, 1)
if mode == 'save':
   model(); ops.setTime(-100.0)
   ops.database('File', folder + '/db'); ops.save(1)
else:
   model(); ops.setCreep(1 if mode == 'creep' else 0)
   sys.stderr.write('MARK\n'); sys.stderr.flush()
   ops.database('File', folder + '/db'); ops.restore(1)
   print('TIME', ops.getTime(), flush=True)
'''


def _run(mode, folder):
   p = subprocess.run([sys.executable, '-c', CHILD, mode, folder], capture_output=True, text=True, timeout=120)
   return p.returncode, p.stdout, p.stderr


def test_the_restore_updates_the_elements_at_the_restored_time(tmp_path):
   code, _, err = _run('save', str(tmp_path))
   assert code == 0, err[-500:]
   code, out, err = _run('no creep', str(tmp_path))
   assert code == 0 and 'TIME -100.0' in out and 'Negative time' not in err, err[-500:]
   code, out, err = _run('creep', str(tmp_path))
   during = err.split('MARK\n', 1)[-1]
   assert 'Negative time (-100' in during, during[-500:]
   assert code == 1 and 'OpenSeesError' in during, during[-500:]     # refused, not ended
