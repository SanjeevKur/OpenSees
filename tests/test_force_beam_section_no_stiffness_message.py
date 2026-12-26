import subprocess
import sys

import pytest

# A force-based element accepts an iteration only when every section gives
# the forces the element asks of it (the commit before this one). A section
# of a perfectly plastic material on its plateau has no stiffness left and
# cannot do that, so an analysis that asks it for more now stops where it
# used to go on with sections out of balance. The user read only "failed to
# get compatible element forces & deformations" and "the Integrator failed".
# The element now says which section, where, how much of its initial
# stiffness it has left, and what carries the analysis on.
#
# The check: a steel cantilever (one rectangular fibre section, ElasticPP
# fibres) with a small lateral load at its top, then shortened by an imposed
# displacement to three times its yield shortening. Once every fibre of a
# section is on the plateau the section has no stiffness and its moment is
# the one the plateau stresses give, while the element asks it for the
# moment of the lateral load: the analysis stops, and the message names the
# element and a section of it, says the section has no stiffness left, and
# names the two ways on (a small hardening, dispBeamColumn). With a hardening
# of 1e-4 the same analysis runs all its steps and prints nothing of the kind.
#
# (A portal pushover was used before: there the sections keep an elastic core
# and whether one loses its last stiffness depends on the rounding of the
# platform, so it stopped on one and not on another. Here the stop does not:
# every one of 45 variants, 30 to 120 steps, a lateral load of 2 to 10 % of
# the yield moment, 10 to 40 layers, stopped with the message, and with the
# hardening every one ran through without it.)

CHILD = r'''
import sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
b, steps, lateral = float(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 3)
L, fy, E, d, w = 3000.0, 0.35, 200.0, 300.0, 150.0
ops.node(1, 0.0, 0.0); ops.node(2, 0.0, L); ops.fix(1, 1, 1, 1)
if b > 0:
   ops.uniaxialMaterial('Steel01', 1, fy, E, b)
else:
   ops.uniaxialMaterial('ElasticPP', 1, E, fy / E)
ops.section('Fiber', 1)
ops.patch('rect', 1, 20, 1, -d / 2, -w / 2, d / 2, w / 2)
ops.geomTransf('Linear', 1)
ops.beamIntegration('Lobatto', 1, 1, 5)
ops.element('forceBeamColumn', 1, 1, 2, 1, 1)
# the lateral load as a fraction of the yield moment at the base
My = fy * w * d * d / 6.0
ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(2, lateral * My / L, 0.0, 0.0)
ops.constraints('Plain'); ops.numberer('RCM'); ops.system('BandGeneral')
ops.test('NormDispIncr', 1e-8, 50, 0); ops.algorithm('Newton')
ops.integrator('LoadControl', 1.0); ops.analysis('Static')
assert ops.analyze(1) == 0
ops.loadConst('-time', 0.0)
# then shorten the column to three times its yield shortening
ops.timeSeries('Linear', 2); ops.pattern('Plain', 2, 2); ops.load(2, 0.0, -1.0, 0.0)
uy = fy / E * L
ops.integrator('DisplacementControl', 2, 2, -3.0 * uy / steps); ops.analysis('Static')
done = 0
for k in range(steps):
   if ops.analyze(1) != 0:
      break
   done += 1
print('DONE', done, flush=True)
'''

CASES = [(60, 0.05), (30, 0.02), (120, 0.1)]


def _run(b, steps, lateral):
   p = subprocess.run([sys.executable, '-c', CHILD, repr(b), str(steps), repr(lateral)],
                      capture_output=True, text=True, timeout=300)
   done = [int(l.split()[1]) for l in p.stdout.splitlines() if l.startswith('DONE')]
   assert done, (p.returncode, p.stdout[-300:], p.stderr[-300:])
   return done[0], p.stderr


@pytest.mark.parametrize('steps,lateral', CASES)
def test_the_element_says_the_section_has_no_stiffness_left(steps, lateral):
   done, err = _run(0.0, steps, lateral)
   assert done < steps
   lines = [l for l in err.splitlines() if 'does not give the forces the element asks of it' in l]
   assert lines, err[-1500:]
   line = lines[-1]
   assert 'forceBeamColumn ' in line and 'section ' in line and 'x/L = ' in line, line
   assert 'the section has no stiffness left' in line, line
   assert 'a small hardening' in line and 'dispBeamColumn' in line, line


@pytest.mark.parametrize('steps,lateral', CASES)
def test_with_hardening_the_analysis_runs_and_says_nothing_of_it(steps, lateral):
   done, err = _run(1e-4, steps, lateral)
   assert done == steps
   assert 'does not give the forces the element asks of it' not in err
