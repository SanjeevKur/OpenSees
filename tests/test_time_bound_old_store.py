import json
import pathlib
import shutil
import subprocess
import sys

# The domain now saves the bound on the rounding of its time with the time,
# in a record of two values (test_series_end_time_rounding.py restores it).
# A database written before holds the time alone: it is still read, with a
# bound of 0 (what a restore gave before), and the domain says once that the
# end of a time series may be missed in the restored analysis.
#
# The check: a model saved by a build from before the change
# (data/time_bound_old_store, made by data/make_time_bound_old_store.py: a
# spring under a Path series of 101 values at dt 0.3, saved after 90 of 100
# steps) is restored in a new program: the time is the saved one, the steps
# after the restore up to the one before the end give the values of the
# uninterrupted run, and the warning appears once. (The last step is not
# checked: with a bound of 0 it is decided as before the change.)

STORE = pathlib.Path(__file__).resolve().parent / 'data' / 'time_bound_old_store'
VALS = [float(i + 1) for i in range(101)]

CHILD = r'''
import json, sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
folder = sys.argv[1]
ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
ops.database('File', folder + '/time_bound_old_store'); ops.restore(1)
ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
ops.test('NormUnbalance', 1e-12, 5); ops.algorithm('Linear'); ops.integrator('LoadControl', 0.3)
ops.analysis('Static')
out = [ops.getTime()]
for k in range(9):
   assert ops.analyze(1) == 0
   out.append(ops.nodeDisp(2, 1))
print('OUT', json.dumps(out), flush=True)
'''


def test_a_database_from_before_is_read_with_a_bound_of_0(tmp_path):
   for f in STORE.iterdir():
      shutil.copy(f, tmp_path / f.name)
   p = subprocess.run([sys.executable, '-c', CHILD, str(tmp_path)], capture_output=True, text=True, timeout=120)
   lines = [l for l in p.stdout.splitlines() if l.startswith('OUT')]
   assert lines, (p.returncode, p.stdout[-300:], p.stderr[-600:])
   out = json.loads(lines[0][4:])
   t = 0.0
   for k in range(90):
      t += 0.3
   assert out[0] == t
   for k, u in enumerate(out[1:], start=91):
      assert abs(u - VALS[k]) <= 1e-9 * VALS[k], (k, u)
   assert p.stderr.count('the database holds no bound on the rounding of the time') == 1, p.stderr[-600:]
