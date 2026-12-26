import subprocess
import sys

# A force-based element accepts an iteration only when every section gives
# the forces the element asks of it (the commit before this one). A section
# of a perfectly plastic material on its plateau has no stiffness left and
# cannot do that, so a pushover of a frame of such elements now stops where
# it used to go on with sections out of balance. The user read only "failed
# to get compatible element forces & deformations" and "the Integrator
# failed". The element now says which section, where, how much of its
# initial stiffness it has left, and what carries the analysis on.
#
# The check: a steel portal (columns and beam of one rectangular fibre
# section, ElasticPP fibres, P-Delta columns), gravity, then a displacement-
# controlled pushover: the analysis stops on the plateau, and the message
# names the element and a section of it, says the section has no stiffness
# left, and names the two ways on (a small hardening, dispBeamColumn). With a
# hardening of 1e-4 the same pushover runs all its steps and prints nothing
# of the kind.

CHILD = r'''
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
done = 0
for k in range(400):
   if ops.analyze(1) != 0:
      break
   done += 1
print('DONE', done, flush=True)
'''


def _run(b):
   p = subprocess.run([sys.executable, '-c', CHILD, repr(b)], capture_output=True, text=True, timeout=300)
   done = [int(l.split()[1]) for l in p.stdout.splitlines() if l.startswith('DONE')]
   assert done, (p.returncode, p.stdout[-300:], p.stderr[-300:])
   return done[0], p.stderr


def test_the_element_says_the_section_has_no_stiffness_left():
   done, err = _run(0.0)
   assert done < 400
   lines = [l for l in err.splitlines() if 'does not give the forces the element asks of it' in l]
   assert lines, err[-1500:]
   line = lines[-1]
   assert 'forceBeamColumn ' in line and 'section ' in line and 'x/L = ' in line, line
   assert 'the section has no stiffness left' in line, line
   assert 'a small hardening' in line and 'dispBeamColumn' in line, line


def test_with_hardening_the_pushover_runs_and_says_nothing_of_it():
   done, err = _run(1e-4)
   assert done == 400
   assert 'does not give the forces the element asks of it' not in err
