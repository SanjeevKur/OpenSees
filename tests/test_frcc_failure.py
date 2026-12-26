"""FRCC remembers its failure as it remembers the rest of its state.

What was right: a path whose every trial was committed, from a new material, with
no crushing before the tension limit was passed.

The two marks, failed in tension and failed in compression, were never set at the
start, belonged to no step and were not copied, sent or reset:
- a trial strain past a limit broke the material for good, committed or not;
- a broken material was broken still after a reset;
- a new material could be broken from the start, by what the memory held.
Crushed material that was pulled past the tension limit carried its full
compression again, because that step took the mark of crushing back.

A material received from a database or another process had no envelopes, which
only the constructor calculated: it carried nothing at all.
"""

import json
import subprocess
import sys

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


# Ec et1 ft1 et2 ft2 etu ftu stu, six for tension, ecp fcp ecu, six for compression, rc
ARGUMENTS = (20000.0, 0.0002, 3.0, 0.02, 4.0, 0.03, 3.0, 300.0, 1.0, 0.9, 0.3, 0.3, 0.2, 0.3,
             0.004, 60.0, 0.012, 1.0, 0.9, 0.3, 0.3, 0.2, 0.3, 1.5)
TORN, CRUSHED = 0.05, -0.08
PROBES = (0.001, -0.002)


def _new():
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.uniaxialMaterial('FRCC', 1, *ARGUMENTS)
   ops.testUniaxialMaterial(1)


def _at(*strains):
   """Committed steps; the stress of the last one."""
   for strain in strains:
      ops.setStrain(strain)
   return ops.getStress()


def test_a_new_material_carries_both_ways():
   _new()
   assert _at(0.0002) == pytest.approx(3.0)
   _new()
   assert _at(-0.004) == pytest.approx(-60.0)


@pytest.mark.parametrize('trial', [TORN, CRUSHED])
@pytest.mark.parametrize('probe', PROBES)
def test_a_trial_that_is_not_committed_leaves_no_trace(trial, probe):
   _new()
   untouched = _at(probe)
   _new()
   ops.setTrialStrain(trial)
   assert ops.getStress() == 0.0
   assert _at(probe) == untouched != 0.0


def test_torn_material_carries_compression_only():
   _new()
   assert _at(TORN) == 0.0
   assert _at(0.001) == 0.0
   assert _at(-0.004) < -50.0


def test_crushed_material_carries_nothing_any_more():
   _new()
   assert _at(CRUSHED) == 0.0
   for strain in (-0.01, 0.001, TORN, 0.001, -0.002, -0.004, -0.01):
      assert _at(strain) == 0.0
      assert ops.getTangent() == 0.0


def test_torn_material_brought_back_to_zero_twice_gives_a_number():
   """The curve then ends where it starts, and its slope was 0/0."""
   _new()
   assert _at(TORN, 0.0, 0.001, -0.002, -0.004) == pytest.approx(-60.0)
   assert _at(0.0) == 0.0
   assert ops.getTangent() == pytest.approx(ARGUMENTS[0])
   assert _at(-0.004) == pytest.approx(-60.0, rel=0.1)


CHILD = r'''
import json, sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
mode, folder, arguments, failure = sys.argv[1], sys.argv[2], json.loads(sys.argv[3]), float(sys.argv[4])
path = [0.0, 0.2*failure, failure, 0.0, 0.0, 0.001, -0.002, -0.004, 0.0, 0.001]
def model():
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 1.0); ops.fix(1, 1)
   ops.uniaxialMaterial('FRCC', 1, *arguments)
   ops.element('truss', 1, 1, 2, 1.0, 1)
   ops.timeSeries('Path', 1, '-dt', 1.0, '-values', *path); ops.pattern('Plain', 1, 1); ops.sp(2, 1, 1.0)
def steps(n):
   ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('UmfPack')
   ops.test('NormDispIncr', 1e-12, 50); ops.algorithm('Newton'); ops.integrator('LoadControl', 1.0)
   ops.analysis('Static')
   forces = []
   for k in range(n):
      assert ops.analyze(1) == 0
      forces.append(ops.basicForce(1)[0])
   return forces
model()
if mode == 'reset':
   steps(3); ops.reset(); ops.wipeAnalysis()
elif mode == 'restore':
   ops.database('File', folder + '/db'); ops.restore(1)
out = steps({'ref': 9, 'save': 3, 'restore': 6, 'reset': 9}[mode])
if mode == 'save':
   ops.database('File', folder + '/db'); ops.save(1)
print('OUT', json.dumps(out), flush=True)
'''


def _run(mode, folder, failure):
   p = subprocess.run([sys.executable, '-c', CHILD, mode, folder, json.dumps(ARGUMENTS), str(failure)],
                      capture_output=True, text=True, timeout=120)
   lines = [l for l in p.stdout.splitlines() if l.startswith('OUT')]
   assert lines, (mode, p.returncode, p.stdout[-300:], p.stderr[-300:])
   return json.loads(lines[0][4:])


@pytest.mark.parametrize('failure', [TORN, CRUSHED])
def test_a_reset_mends_it(tmp_path, failure):
   assert _run('reset', str(tmp_path), failure) == _run('ref', str(tmp_path), failure)


@pytest.mark.parametrize('failure', [TORN, CRUSHED, 0.01, -0.005])
def test_a_restored_material_goes_on_as_it_was(tmp_path, failure):
   ref = _run('ref', str(tmp_path), failure)
   _run('save', str(tmp_path), failure)
   assert _run('restore', str(tmp_path), failure) == pytest.approx(ref[3:], rel=1e-12, abs=1e-12)
