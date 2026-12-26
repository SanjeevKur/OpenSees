"""An integrator that follows a path, made beyond a limit point, goes on along it.

What was right: an integrator that is kept goes on, and every point is on the
path. But the direction was the integrator's own: a new one started by
increasing the load. Beyond a peak that is the way back, with every analyze
returning 0; so a script that shortens the step after a failure, for which it
must make a new integrator, was sent back up the path.

The domain now keeps the last committed step of a static analysis, and a new
integrator takes its first direction from it:

- after an integrator that chooses the sign of the load itself (ArcLength,
  ArcLength1, HSConstraint, MinUnbalDispNorm, EQPath): on along that step;
- after one that does not (LoadControl, DisplacementControl): on along it
  beyond a limit point, where the tangent has a negative eigenvalue; otherwise
  the load increases, as at the start of any analysis. After unloading by
  DisplacementControl an ArcLength loads again.

What tells is the entry of the inverse of the tangent at the dof c that
DisplacementControl prescribed. Where the tangent without c is positive definite,
that is, the model is stable with c held, the entry is negative exactly if the
tangent has a negative eigenvalue. The work of the load on its own displacement
does not tell: where the loaded point moves back (a snap-back) it is positive on
the falling path.

Beyond a bifurcation the tangent without c is not positive definite. The number of
negative eigenvalues does not tell there: a symmetric deep arch has one from the
bifurcation on, while the load still rises for a long way. The entry of the
inverse does: it changes its sign at the limit point of the path followed.

The step is forgotten, and the load increases, after anything else that
happens to the model: reset, setTime, loadConst, a change of the loads or of
the model, a step of a transient analysis.

A negative increment of MinUnbalDispNorm decreases the load in the first step.
It was multiplied with the direction of the last step as well: every second
step went back.

The oracle is the closed form of a shallow arch, as in
test_limit_point_integrators.py.
"""

import math
import os
import re
import subprocess

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


B, H, EA = 10.0, 0.5, 1.0e5
L0 = math.hypot(B, H)

KINDS = [('ArcLength', 0.0), ('ArcLength1', 0.0), ('HSConstraint', 1.0, 0.0, 1.0), ('MinUnbalDispNorm',)]
NAMES = [k[0] for k in KINDS]
SPRINGS = [None, 30.0, 8.0]
SPRING_NAMES = ['one dof', 'two dofs', 'snap back']


def _load(v):
   length = math.hypot(B, H - v)
   return EA*(L0 - length)/L0*(H - v)/length


PEAK = max(range(1, 500), key=lambda i: _load(i*0.001))*0.001
VALLEY = 2.0*H - PEAK


def _analysis(system='FullGeneral', constraints=('Plain',), numberer='Plain'):
   ops.constraints(*constraints); ops.numberer(numberer); ops.system(system)
   ops.test('NormDispIncr', 1e-10, 200); ops.algorithm('Newton')


def _arch(spring=None, **analysis):
   ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
   ops.node(1, 0.0, 0.0); ops.node(2, B, H); ops.fix(1, 1, 1); ops.fix(2, 1, 0)
   ops.uniaxialMaterial('Elastic', 1, EA)
   ops.element('corotTruss', 1, 1, 2, 1.0, 1)
   loaded = 2
   if spring is not None:
      ops.node(3, B, H); ops.fix(3, 1, 0)
      ops.uniaxialMaterial('Elastic', 2, spring)
      ops.element('zeroLength', 2, 2, 3, '-mat', 2, '-dir', 2)
      loaded = 3
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(loaded, 0.0, -1.0)
   _analysis(**analysis)


def _v():
   return -ops.nodeDisp(2, 2)


def _to(v, step=0.01):
   """By DisplacementControl of the crown."""
   n = round((v - _v())/step)
   ops.integrator('DisplacementControl', 2, 2, -math.copysign(step, n)); ops.analysis('Static')
   assert ops.analyze(abs(n)) == 0
   assert ops.getTime() == pytest.approx(_load(_v()), abs=1e-5)


def _make(kind, size):
   ops.integrator(kind[0], size, *kind[1:])


def _size(kind, spring, i):
   # MinUnbalDispNorm is given a load, the others a length
   return 0.05*1.2**i if kind[0] == 'MinUnbalDispNorm' else 0.004*1.2**i


def _goes(expected):
   """One step; whether it went to the expected side, on the path."""
   v = _v()
   assert ops.analyze(1) == 0
   assert ops.getTime() == pytest.approx(_load(_v()), abs=1e-5)
   assert (_v() - v)*expected > 0.0, (v, _v())


@pytest.mark.parametrize('spring', SPRINGS, ids=SPRING_NAMES)
@pytest.mark.parametrize('kind', KINDS, ids=NAMES)
def test_a_new_integrator_goes_on_beyond_the_peak(kind, spring):
   for v in (PEAK + 0.02, 0.5, VALLEY - 0.03):
      for i in range(10):
         _arch(spring)
         _to(round(v, 2))
         _make(kind, _size(kind, spring, i))
         _goes(+1)


@pytest.mark.parametrize('spring', SPRINGS, ids=SPRING_NAMES)
@pytest.mark.parametrize('kind', KINDS, ids=NAMES)
def test_an_integrator_made_anew_at_every_step_follows_the_whole_path(kind, spring):
   _arch(spring)
   _make(kind, _size(kind, spring, 4)); ops.analysis('Static')
   for i in range(4000):
      _goes(+1)
      if _v() > 2.0*H:
         break
      _make(kind, _size(kind, spring, 4 + i % 3))
   assert _v() > 2.0*H


@pytest.mark.parametrize('spring', SPRINGS, ids=SPRING_NAMES)
@pytest.mark.parametrize('kind', KINDS, ids=NAMES)
def test_after_unloading_the_load_increases(kind, spring):
   # before the peak and beyond the valley the tangent is positive definite
   for up, back in ((PEAK - 0.02, PEAK - 0.08), (VALLEY + 0.2, VALLEY + 0.1)):
      _arch(spring)
      _to(round(up, 2)); _to(round(back, 2))
      _make(kind, _size(kind, spring, 3))
      _goes(+1)


def test_after_unloading_from_a_softened_state_the_load_increases():
   # softening from 10 at 0.1; unloading has the first stiffness of 100
   for spring in (50.0, 5.0):
      for new, expected in ((False, +1), (True, +1)):
         ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
         for n in (1, 2, 3):
            ops.node(n, 0.0)
         ops.fix(1, 1)
         ops.uniaxialMaterial('Hysteretic', 1, 10.0, 0.1, 4.0, 1.0, 3.0, 3.0,
                              -10.0, -0.1, -4.0, -1.0, -3.0, -3.0, 1.0, 1.0, 0.0, 0.0)
         ops.uniaxialMaterial('Elastic', 2, spring)
         ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
         ops.element('zeroLength', 2, 2, 3, '-mat', 2, '-dir', 1)
         ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(3, 1.0)
         _analysis()
         ops.integrator('DisplacementControl', 2, 1, 0.02); ops.analysis('Static')
         assert ops.analyze(20) == 0
         softened = ops.getTime()
         assert softened == pytest.approx(10.0 - 6.0*(0.4 - 0.1)/0.9, abs=1e-8)
         if new:                          # unloaded: the load increases again
            ops.integrator('DisplacementControl', 2, 1, -0.02)
            assert ops.analyze(2) == 0
            assert ops.getTime() == pytest.approx(softened - 4.0, abs=1e-8)
         u, t = ops.nodeDisp(2, 1), ops.getTime()
         ops.integrator('ArcLength', 0.01, 0.0)
         assert ops.analyze(1) == 0
         assert (ops.nodeDisp(2, 1) - u)*expected > 0.0
         assert (ops.getTime() > t) == new


FORGET = {
   'setTime': lambda: ops.setTime(ops.getTime()),
   'a nodal load': lambda: ops.load(2, 0.0, -1.0e-9),
   'a load pattern': lambda: (ops.timeSeries('Linear', 9), ops.pattern('Plain', 9, 9)),
   'domainChange': lambda: ops.domainChange(),
   'an element': lambda: ops.element('corotTruss', 9, 1, 2, 1.0e-12, 1),
}


@pytest.mark.parametrize('change', list(FORGET))
def test_the_step_is_forgotten_after(change):
   _arch()
   _to(0.5)
   FORGET[change]()
   v = _v()
   ops.integrator('ArcLength', 0.01, 0.0)
   assert ops.analyze(1) == 0
   assert _v() < v


def test_the_step_is_forgotten_after_loadconst():
   # the loads are constant from here on, and a new pattern gives the path
   _arch()
   _to(0.5)
   held = _load(_v())
   ops.loadConst('-time', 0.0)
   ops.timeSeries('Linear', 2); ops.pattern('Plain', 2, 2); ops.load(2, 0.0, -1.0)
   v = _v()
   ops.integrator('ArcLength', 0.01, 0.0)
   assert ops.analyze(1) == 0
   assert _v() < v
   assert ops.getTime() > 0.0
   assert held + ops.getTime() == pytest.approx(_load(_v()), abs=1e-5)


def test_after_reset_the_load_increases():
   _arch()
   _to(0.5)
   ops.reset()
   ops.integrator('ArcLength', 0.01, 0.0)
   _goes(+1)
   assert _v() == pytest.approx(0.01, abs=1e-9)


@pytest.mark.parametrize('kind', KINDS, ids=NAMES)
def test_a_kept_integrator_loads_after_a_reset(kind):
   # beyond the peak its last step decreased the load
   _arch(30.0)
   _to(0.4)
   _make(kind, _size(kind, 30.0, 3))
   for _ in range(3):
      _goes(+1)
   ops.reset()
   _goes(+1)
   assert ops.getTime() > 0.0


def test_a_kept_negative_increment_unloads_after_a_reset():
   _arch(30.0)
   _to(0.1)
   ops.integrator('MinUnbalDispNorm', -0.2)
   _goes(-1)
   ops.reset()
   _goes(-1)
   _goes(-1)
   assert ops.getTime() < 0.0


def test_a_script_can_ask_for_it():
   assert 'newIntegratorGoesOnAlongPath' in ops.capabilities()


def test_a_new_analysis_goes_on_too():
   _arch(30.0)
   _to(0.5)
   ops.wipeAnalysis()
   _analysis('ProfileSPD', numberer='RCM')
   ops.integrator('ArcLength', 0.01, 0.0); ops.analysis('Static')
   _goes(+1)


@pytest.mark.parametrize('constraints', [('Transformation',), ('Penalty', 1e8, 1e8)], ids=lambda c: c[0])
@pytest.mark.parametrize('spring', [30.0, 8.0], ids=['two dofs', 'snap back'])
def test_with_tied_nodes(constraints, spring):
   # node 4 is tied to the crown and carries the spring; it is held, then
   # the crown is. Lagrange is not here: these integrators measure its
   # multipliers, which are forces, as displacements.
   for held in (2, 4):
      for v, back, expected in ((0.5, 0.0, +1), (0.16, 0.06, +1)):
         ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
         ops.node(1, 0.0, 0.0); ops.node(2, B, H); ops.node(3, B, H); ops.node(4, B, H)
         ops.fix(1, 1, 1); ops.fix(2, 1, 0); ops.fix(3, 1, 0); ops.fix(4, 1, 0)
         ops.equalDOF(2, 4, 2)
         ops.uniaxialMaterial('Elastic', 1, EA); ops.uniaxialMaterial('Elastic', 2, spring)
         ops.element('corotTruss', 1, 1, 2, 1.0, 1)
         ops.element('zeroLength', 2, 4, 3, '-mat', 2, '-dir', 2)
         ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(3, 0.0, -1.0)
         _analysis(constraints=constraints)
         ops.test('NormDispIncr', 1e-9, 200)
         ops.integrator('DisplacementControl', held, 2, -0.01); ops.analysis('Static')
         assert ops.analyze(round(v/0.01)) == 0
         if back:
            ops.integrator('DisplacementControl', held, 2, 0.01)
            assert ops.analyze(round(back/0.01)) == 0
         u = _v()
         ops.integrator('ArcLength', 0.01, 0.0)
         assert ops.analyze(1) == 0
         assert (_v() - u)*expected > 0.0, (held, v, back)
         assert ops.getTime() == pytest.approx(_load(_v()), abs=1e-3)


CROWN = 11


def _deep_arch():
   """Pinned, 200 by 60, loaded at the crown, without an imperfection: the
   symmetric path has a bifurcation where the crown is 9 down and the limit of the
   load at 31.7."""
   ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 3)
   ops.geomTransf('Corotational', 1)
   for i in range(21):
      ops.node(i + 1, 10.0*i - 100.0, 60.0*(1.0 - (0.1*i - 1.0)**2))
   ops.fix(1, 1, 1, 0); ops.fix(21, 1, 1, 0)
   for i in range(1, 21):
      ops.element('elasticBeamColumn', i, i, i + 1, 10.0, 2.0e4, 20.0, 1)
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(CROWN, 0.0, -1.0, 0.0)
   _analysis()
   ops.test('NormDispIncr', 1e-9, 50)


def _crown(node, v, step=0.5):
   ops.integrator('DisplacementControl', node, 2, step if v < 0.0 else -step)
   ops.analysis('Static')
   assert ops.analyze(round(abs(v)/step)) == 0


def _negative_eigenvalues(a):
   # as many as negative pivots
   n = round(math.sqrt(len(a)))
   k = [a[i*n:i*n + n] for i in range(n)]
   for j in range(n):
      for i in range(j + 1, n):
         f = k[i][j]/k[j][j]
         k[i] = [x - f*y for x, y in zip(k[i], k[j])]
   return sum(k[j][j] < 0.0 for j in range(n))


@pytest.mark.parametrize('kind', KINDS, ids=NAMES)
@pytest.mark.parametrize('v, count, rises', [(5.0, 0, True), (12.0, 1, True), (20.0, 1, True), (28.0, 1, True),
                                             (36.0, 2, False), (60.0, 2, False), (100.0, 2, False), (120.0, 0, True)])
def test_beyond_a_bifurcation(v, count, rises, kind):
   size = 2.0 if kind[0] == 'MinUnbalDispNorm' else 0.2
   for back in (0.0, 2.0):
      _deep_arch()
      _crown(CROWN, v + back)
      assert _negative_eigenvalues(ops.printA('-ret')) == count
      if back:
         _crown(CROWN, -back)
      u, t = -ops.nodeDisp(CROWN, 2), ops.getTime()
      _make(kind, size)
      assert ops.analyze(1) == 0
      now, load = -ops.nodeDisp(CROWN, 2), ops.getTime()
      # on along the last step; unloaded, up with the load unless it is beyond the limit
      assert (now > u) == (back == 0.0 or rises)
      assert (load > t) == (rises or back != 0.0)
      # on the symmetric path
      _deep_arch()
      _crown(CROWN, now, now/round(2.0*now))
      assert ops.getTime() == pytest.approx(load, abs=1e-4)


@pytest.mark.parametrize('v, back, rises', [(6.0, 0.0, True), (6.0, 2.0, True), (20.0, 2.0, True), (40.0, 0.0, False)])
def test_the_prescribed_node_is_tied_in_another_direction(v, back, rises):
   # node 30 carries the load over a spring and is tied to the crown in x and in
   # the rotation. Its first equation is its own y, the second the x of the crown
   _deep_arch()
   ops.node(30, 0.0, 60.0); ops.equalDOF(CROWN, 30, 1, 3)
   ops.uniaxialMaterial('Elastic', 1, 1.0e4)
   ops.element('zeroLength', 30, CROWN, 30, '-mat', 1, '-dir', 2)
   ops.remove('loadPattern', 1)
   ops.timeSeries('Linear', 2); ops.pattern('Plain', 2, 2); ops.load(30, 0.0, -1.0, 0.0)
   _analysis(constraints=('Transformation',)); ops.test('NormDispIncr', 1e-9, 50)
   _crown(30, v)
   assert -ops.nodeDisp(30, 2) == pytest.approx(v, abs=1e-8)
   if back:
      _crown(30, -back)
   u, t = -ops.nodeDisp(30, 2), ops.getTime()
   ops.integrator('ArcLength', 0.2, 0.0)
   assert ops.analyze(1) == 0
   assert -ops.nodeDisp(30, 2) > u
   assert (ops.getTime() > t) == rises


def test_the_prescribed_dof_is_fixed_afterwards():
   # the model is another one: the load increases, without the dof
   _arch(30.0, system='BandGeneral')
   _to(0.5)
   ops.fix(2, 0, 1)
   t = ops.getTime()
   ops.integrator('ArcLength', 0.01, 0.0)
   assert ops.analyze(1) == 0
   assert ops.getTime() > t
   assert _v() == pytest.approx(0.5, abs=1e-9)


def test_a_failed_step_changes_nothing():
   _arch()
   _to(0.5)
   ops.integrator('ArcLength', 0.01, 0.0)
   ops.test('NormDispIncr', 1e-30, 1)
   assert ops.analyze(1) != 0
   ops.test('NormDispIncr', 1e-10, 200)
   ops.integrator('ArcLength', 0.005, 0.0)
   _goes(+1)


def test_after_unloading_by_loadcontrol_the_load_increases():
   _arch()
   ops.integrator('LoadControl', 0.5*_load(0.1)); ops.analysis('Static')
   assert ops.analyze(1) == 0
   ops.integrator('LoadControl', -0.2*_load(0.1))
   assert ops.analyze(1) == 0
   ops.integrator('ArcLength', 0.01, 0.0)
   _goes(+1)


def test_after_unloading_by_a_negative_increment_the_load_increases():
   # a negative increment is told to unload, it does not choose the direction
   _arch(30.0)
   _to(0.15)
   ops.integrator('MinUnbalDispNorm', -0.2)
   assert ops.analyze(2) == 0
   ops.integrator('MinUnbalDispNorm', 0.1)
   _goes(+1)


EQPATH = """
model basic -ndm 2 -ndf 2
node 1 0 0; node 2 10 0.5; node 3 10 0.5; fix 1 1 1; fix 2 1 0; fix 3 1 0
uniaxialMaterial Elastic 1 1.0e5; element corotTruss 1 1 2 1.0 1
uniaxialMaterial Elastic 2 30.0; element zeroLength 2 2 3 -mat 2 -dir 2
timeSeries Linear 1; pattern Plain 1 1 {load 3 0 -1}
constraints Plain; numberer Plain; system FullGeneral; test NormDispIncr 1e-10 200; algorithm Newton
integrator DisplacementControl 2 2 -0.01; analysis Static
set first [analyze 50]
set v [nodeDisp 2 2]
integrator EQPath 0.01 1
puts "result $first [analyze 1] $v [nodeDisp 2 2] [getTime]"
"""


@pytest.mark.skipif(not os.environ.get('OPENSEES_TCL_EXE'), reason='needs OPENSEES_TCL_EXE: Python has no EQPath')
def test_eqpath_goes_on_beyond_the_peak(tmp_path):
   (tmp_path/'eqpath.tcl').write_text(EQPATH)
   run = subprocess.run([os.environ['OPENSEES_TCL_EXE'], 'eqpath.tcl'], cwd=tmp_path, capture_output=True,
                        text=True, timeout=60)
   line = re.search(r'result (\S+) (\S+)\s+(\S+)\s+(\S+)\s+(\S+)', run.stdout + run.stderr)
   assert line, (run.stdout + run.stderr)[-600:]
   first, second, before, after, load = map(float, line.groups())
   assert first == second == 0.0
   assert -after > -before
   assert load == pytest.approx(_load(-after), abs=1e-5)


@pytest.mark.parametrize('v, first', [(0.5, +1), (0.1, -1)], ids=['beyond the peak', 'before the peak'])
def test_a_negative_increment_decreases_the_load_and_goes_on(v, first):
   _arch()
   _to(v)
   ops.integrator('MinUnbalDispNorm', -0.2)
   t = ops.getTime()
   _goes(first)
   assert ops.getTime() < t
   for _ in range(8):                     # every second one went back
      _goes(first)


def test_a_negative_increment_after_a_failed_step():
   _arch(30.0)                            # with one dof it converges at once
   _to(0.1)
   ops.integrator('MinUnbalDispNorm', -0.2)
   ops.test('NormDispIncr', 1e-30, 1)
   assert ops.analyze(1) != 0
   ops.test('NormDispIncr', 1e-10, 200)
   for _ in range(4):
      _goes(-1)


def test_a_transient_step_is_not_a_step_of_the_path():
   _arch()
   ops.mass(2, 1.0, 1.0)
   _to(0.5)
   ops.wipeAnalysis()
   _analysis()
   ops.integrator('Newmark', 0.5, 0.25); ops.analysis('Transient')
   assert ops.analyze(1, 1.0e-6) == 0
   ops.wipeAnalysis()
   _analysis()
   v = _v()
   ops.integrator('ArcLength', 0.01, 0.0); ops.analysis('Static')
   assert ops.analyze(1) == 0
   assert _v() < v
