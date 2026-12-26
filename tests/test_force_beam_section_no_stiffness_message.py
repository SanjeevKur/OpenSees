import subprocess
import sys

import pytest

# A force-based element accepts an iteration only when every section gives
# the forces the element asks of it (the commit before this one). Before,
# a pushover of a perfectly plastic frame accepted steps whose sections were
# out of balance (up to 1 % of the plastic moment). When the element fails,
# the user read only "failed to get compatible element forces &
# deformations"; the element now says which section, where, how much of its
# initial stiffness it has left in its weakest component, and, when that is
# less than 1 %, that the section is on a plateau and what carries the
# analysis on (a small hardening, dispBeamColumn).
#
# Two checks, kept apart so that the message does not hang on the numerics:
#
# 1. The message. A beam bent evenly (both ends held in x and y, end rotations
#    -1 and +1 imposed by sp, Penalty constraints), so every section is in the
#    same state; its moment-curvature is Steel01 (Fy 1, E 8, hardening b)
#    inside InitStrainMaterial with a strain of 1, so the sections start on the
#    plateau with a stiffness of exactly b of the initial; an accuracy the
#    element cannot reach (-iter 10 -1.0). The element fails at once (-3) and
#    names the stiffness left: with b = 1/1024 (below 1 %) it says the section
#    is on its plateau, with b = 1/64 (above) it does not, nor without the start
#    strain (all of it left). The section it names comes from rounding and is
#    not checked.
#
# 2. The balance. The steel portal (columns and beam of one rectangular fibre
#    section, ElasticPP fibres, P-Delta columns), gravity, then a displacement-
#    controlled pushover: at every accepted step every section gives the forces
#    the element's end forces ask of it, to 1e-12 of the plastic moment. The
#    step at which the perfectly plastic portal stops depends on the rounding
#    of the platform (312 on one, all 400 on another) and is not checked; with
#    a hardening of 1e-4 it runs all 400 steps.

EVEN = r'''
import sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
b, npts, strength, init = float(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 3)
ops.node(1, 0.0, 0.0); ops.node(2, 4.0, 0.0)
ops.fix(1, 1, 1, 0); ops.fix(2, 1, 1, 0)
ops.uniaxialMaterial('Elastic', 1, 64.0)
ops.uniaxialMaterial('Steel01', 2, 1.0 + strength, 8.0, b)
ops.uniaxialMaterial('InitStrainMaterial', 3, 2, init)
ops.section('Aggregator', 1, 1, 'P', 3, 'Mz')
ops.geomTransf('Linear', 1)
ops.beamIntegration('Lobatto', 1, 1, npts)
ops.element('forceBeamColumn', 1, 1, 2, 1, 1, '-iter', 10, -1.0)
ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1)
ops.sp(1, 3, -1.0); ops.sp(2, 3, 1.0)
ops.constraints('Penalty', 1e8, 1e8); ops.numberer('Plain'); ops.system('FullGeneral')
ops.test('NormDispIncr', 1e-8, 10); ops.algorithm('Newton')
ops.integrator('LoadControl', 1.0 / 1024); ops.analysis('Static')
print('RESULT', ops.analyze(1), flush=True)
'''

PORTAL = r'''
import sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
b = float(sys.argv[1])
ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 3)
h, span, fy, E, d, w = 3000.0, 6000.0, 0.35, 200.0, 300.0, 150.0
for i, (x, y) in enumerate([(0, 0), (span, 0), (0, h), (span, h)], 1):
   ops.node(i, x, y)
ops.fix(1, 1, 1, 1); ops.fix(2, 1, 1, 1)
if b > 0:
   ops.uniaxialMaterial('Steel01', 1, fy, E, b)
else:
   ops.uniaxialMaterial('ElasticPP', 1, E, fy / E)
ops.section('Fiber', 1)
ops.patch('rect', 1, 20, 1, -d / 2, -w / 2, d / 2, w / 2)
ops.geomTransf('PDelta', 1); ops.geomTransf('Linear', 2)
ops.beamIntegration('Lobatto', 1, 1, 5)
ops.element('forceBeamColumn', 1, 1, 3, 1, 1); ops.element('forceBeamColumn', 2, 2, 4, 1, 1)
ops.element('forceBeamColumn', 3, 3, 4, 2, 1)
ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1)
ops.load(3, 0.0, -100.0, 0.0); ops.load(4, 0.0, -100.0, 0.0)
ops.constraints('Plain'); ops.numberer('RCM'); ops.system('BandGeneral')
ops.test('NormDispIncr', 1e-8, 50, 0); ops.algorithm('Newton')
ops.integrator('LoadControl', 0.1); ops.analysis('Static')
ops.analyze(10); ops.loadConst('-time', 0.0)
ops.timeSeries('Linear', 2); ops.pattern('Plain', 2, 2); ops.load(3, 1.0, 0.0, 0.0)
ops.integrator('DisplacementControl', 3, 1, 0.04 * h / 400); ops.analysis('Static')
Mp = fy * w * d * d / 4.0
worst = 0.0
done = 0
for k in range(400):
   if ops.analyze(1) != 0:
      break
   done += 1
   # each section's forces against those the element's end forces ask of it:
   # P = N and M = (x/L - 1) Mi + (x/L) Mj; the axial force weighed by d/2
   for e in (1, 2, 3):
      N, Mi, Mj = ops.eleResponse(e, 'basicForce')
      xs = ops.eleResponse(e, 'integrationPoints')
      length = sum(ops.eleResponse(e, 'integrationWeights'))
      for i, x in enumerate(xs, 1):
         P, M = ops.eleResponse(e, 'section', i, 'force')
         r = x / length
         worst = max(worst, abs(P - N) * d / 2.0, abs(M - ((r - 1.0) * Mi + r * Mj)))
print('DONE', done, worst / Mp, flush=True)
'''

PLATEAU = 'the section has no stiffness left'


def _child(script, *args):
   p = subprocess.run([sys.executable, '-c', script] + [repr(a) for a in args],
                      capture_output=True, text=True, timeout=300)
   return p.stdout, p.stderr


def _even(b, npts, strength, init):
   out, err = _child(EVEN, b, npts, strength, init)
   result = [int(l.split()[1]) for l in out.splitlines() if l.startswith('RESULT')]
   assert result, (out[-300:], err[-300:])
   lines = [l for l in err.splitlines() if 'does not give the forces the element asks of it' in l]
   assert lines, err[-1500:]
   return result[0], lines[-1]


@pytest.mark.parametrize('npts', [3, 5])
@pytest.mark.parametrize('strength', [k * 0.25e-6 for k in range(-4, 5)])
def test_a_section_on_its_plateau_is_named(npts, strength):
   result, line = _even(1.0 / 1024, npts, strength, 1.0)
   assert result == -3
   assert 'forceBeamColumn 1: section ' in line and 'x/L = ' in line, line
   assert 'its bending (Mz) stiffness is 0.000976562 of its initial' in line, line
   assert PLATEAU in line, line
   assert 'a small hardening' in line and 'dispBeamColumn' in line, line


def test_a_section_with_more_than_one_percent_left_is_not_called_a_plateau():
   result, line = _even(1.0 / 64, 5, 0.0, 1.0)
   assert result == -3
   assert 'its bending (Mz) stiffness is 0.015625 of its initial' in line, line
   assert PLATEAU not in line, line


def test_a_section_with_all_its_stiffness_is_not_called_a_plateau():
   result, line = _even(1.0 / 1024, 5, 0.0, 0.0)
   assert result == -3
   assert 'stiffness is 1 of its initial' in line, line
   assert PLATEAU not in line, line


@pytest.mark.parametrize('b', [0.0, 1e-4])
def test_every_accepted_step_of_the_portal_is_in_balance(b):
   out, err = _child(PORTAL, b)
   done = [l.split() for l in out.splitlines() if l.startswith('DONE')]
   assert done, (out[-300:], err[-300:])
   steps, worst = int(done[0][1]), float(done[0][2])
   assert steps >= 1
   assert worst <= 1e-12, worst
   if b > 0:
      assert steps == 400
      assert 'does not give the forces the element asks of it' not in err
