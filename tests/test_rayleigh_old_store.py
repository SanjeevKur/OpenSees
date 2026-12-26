import json
import pathlib
import shutil
import subprocess
import sys

# Nodes, trusses, corotTrusses and zeroLength elements now save their
# Rayleigh factors, in records longer than before (see
# test_rayleigh_restore.py). A database written before has the shorter
# records: it is still read, with Rayleigh factors of 0 as it was before, and
# each class says once that the database holds none.
#
# The check: a model saved by a build from before the change
# (data/rayleigh_old_store, made by data/make_rayleigh_old_store.py: a
# zeroLength, a truss and a corotTruss in a chain, no Rayleigh damping, saved
# after 50 of 100 steps) is restored in a new program; the 50 steps after the
# restore give the displacements of the uninterrupted run, and the four
# warnings appear once each.

STORE = pathlib.Path(__file__).resolve().parent / 'data' / 'rayleigh_old_store'

CHILD = r'''
import json, sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
mode, folder = sys.argv[1], sys.argv[2]
def model():
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(0, 0.0); ops.node(1, 0.0); ops.node(2, 1.0); ops.node(3, 2.0); ops.fix(0, 1)
   ops.mass(1, 2.0); ops.mass(2, 1.0); ops.mass(3, 1.5)
   ops.uniaxialMaterial('Elastic', 1, 200.0)
   ops.element('zeroLength', 1, 0, 1, '-mat', 1, '-dir', 1)
   ops.element('truss', 2, 1, 2, 1.0, 1)
   ops.element('corotTruss', 3, 2, 3, 1.0, 1)
   ops.timeSeries('Trig', 1, 0.0, 50.0, 0.9, '-factor', 1.0); ops.pattern('Plain', 1, 1)
   ops.load(1, 3.0); ops.load(3, 2.0)
def analysis():
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral'); ops.test('NormUnbalance', 1e-10, 20)
   ops.algorithm('Newton'); ops.integrator('Newmark', 0.5, 0.25); ops.analysis('Transient')
out = []
if mode == 'ref':
   model(); analysis()
   for k in range(100):
      assert ops.analyze(1, 0.01) == 0
      out.append([ops.nodeDisp(n, 1) for n in (1, 2, 3)])
else:
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.database('File', folder + '/rayleigh_old_store'); ops.restore(1); analysis()
   for k in range(50):
      assert ops.analyze(1, 0.01) == 0
      out.append([ops.nodeDisp(n, 1) for n in (1, 2, 3)])
print('OUT', json.dumps(out), flush=True)
'''


def _run(mode, folder):
   p = subprocess.run([sys.executable, '-c', CHILD, mode, folder], capture_output=True, text=True, timeout=120)
   lines = [l for l in p.stdout.splitlines() if l.startswith('OUT')]
   assert lines, (mode, p.returncode, p.stdout[-300:], p.stderr[-600:])
   return json.loads(lines[0][4:]), p.stderr


def test_a_database_from_before_is_read_with_no_rayleigh_factors(tmp_path):
   for f in STORE.iterdir():
      shutil.copy(f, tmp_path / f.name)
   ref, _ = _run('ref', str(tmp_path))
   res, err = _run('restore', str(tmp_path))
   peak = max(abs(v) for row in ref for v in row)
   assert max(abs(a - b) for ra, rb in zip(res, ref[50:]) for a, b in zip(ra, rb)) <= 1e-12 * peak
   for cls in ('Node::recvSelf()', 'Truss::recvSelf()', 'CorotTruss::recvSelf()', 'ZeroLength::recvSelf'):
      assert err.count('WARNING ' + cls + ' - the database holds no Rayleigh') + \
         err.count('WARNING ' + cls + ' -- the database holds no Rayleigh') == 1, (cls, err[-800:])
