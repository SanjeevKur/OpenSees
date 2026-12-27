import json
import math
import subprocess
import sys

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# The analysis time is a running sum of the steps, so after N steps it is a
# few roundings away from the time the steps add up to. A series that ends
# (Path, Peer) or has a window (Rectangular, Trig, Triangle, ...) compared
# that sum with its end exactly: when the sum landed a few ulps past the end,
# the last value was lost (0 instead of it) at the very step meant to reach
# it; when it landed a few ulps before a window's start, the first value was
# lost. Which of the two happened depended on the step size, the number of
# steps and the start time, not on the user's data.
#
# The domain now keeps a bound on the rounding of its own time: each change
# of the time adds half an ulp of the new time (the most one addition can
# round); a commit keeps it, a revert goes back to the committed bound; it is
# 0 again only where the user gives the time (setTime, loadConst -time, wipe)
# and is saved and restored with the time. The series decide whether a time
# is at their limit within that bound plus one ulp of the limit
# (TimeSeries::isAfter, isBefore), through getFactorAt(time, tolerance).
# Each keeps its own rule for a time at the limit; a time a real step away
# is decided as before.
#
# The checks (a spring k = 1 under a load of 1 scaled by the series: the
# displacement is the factor; for the transient integrators the pattern's
# load factor re-applied at the domain's own final time by a static step of
# 0): the end reached by summed steps gives the last value, one step after it
# gives 0 (or the last value with -useLast); a window's first and last steps
# are in it, the steps before and after are not. The cases were chosen with
# a simulation of the C++ arithmetic in IEEE doubles, which agrees with a
# build without the change case for case (324 of 324 in the grid below).


def _spring(series_args, t0=0.0):
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1)
   ops.uniaxialMaterial('Elastic', 1, 1.0)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.timeSeries(*series_args)
   ops.pattern('Plain', 1, 1); ops.load(2, 1.0)


def _static(h, t0=0.0):
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormUnbalance', 1e-12, 5); ops.algorithm('Linear'); ops.integrator('LoadControl', h)
   ops.analysis('Static')
   if t0 != 0.0:
      ops.setTime(t0)


DTS = [0.1, 0.01, 0.02, 0.005, 0.001, 0.003, 0.007, 0.0125, 0.05, 0.3, 0.7, 1.1]
NPTS = [3, 11, 101]
STEPS_PER = [1, 3, 7]
STARTS = [0.0, 0.1, 10.0]
GRID = [(dt, n, m, t0) for dt in DTS for n in NPTS for m in STEPS_PER for t0 in STARTS]


def _end_and_after(form, dt, n, m, t0, use_last=False):
   vals = [float(i + 1) for i in range(n)]
   if form == '-dt':
      args = ['Path', 1, '-dt', dt, '-values', *vals, '-startTime', t0]
   else:
      args = ['Path', 1, '-time', *[t0 + i * dt for i in range(n)], '-values', *vals]
   if use_last:
      args.append('-useLast')
   _spring(args)
   _static(dt / m, t0)
   assert ops.analyze((n - 1) * m) == 0
   at_end = ops.nodeDisp(2, 1)
   assert ops.analyze(1) == 0
   after = ops.nodeDisp(2, 1)
   ops.wipe()
   return at_end, after, vals[-1]


@pytest.mark.parametrize('form', ['-dt', '-time'])
def test_the_end_reached_by_summed_steps_gives_the_last_value(form):
   lost, loaded_after = [], []
   for dt, n, m, t0 in GRID:
      at_end, after, last = _end_and_after(form, dt, n, m, t0)
      if abs(at_end - last) > 1e-9 * last:
         lost.append((dt, n, m, t0, at_end))
      if after != 0.0:
         loaded_after.append((dt, n, m, t0, after))
   assert not lost, '%d of %d ends lost, e.g. %s' % (len(lost), len(GRID), lost[:3])
   assert not loaded_after, loaded_after[:3]


def test_use_last_after_the_end_reached_by_summed_steps():
   wrong = []
   for dt, n, m, t0 in GRID[::5]:
      at_end, after, last = _end_and_after('-dt', dt, n, m, t0, use_last=True)
      if abs(at_end - last) > 1e-9 * last or after != last:
         wrong.append((dt, n, m, t0, at_end, after))
   assert not wrong, wrong[:3]


# long runs: (start time, step, number of steps); the series has three values
# 1, 2, 3 at a spacing of N/2 steps
LONG = [(1000.0, 0.01, 10**6), (1000.0, 0.007, 10**5), (1000.0, 0.007, 10**4),
        (1.0, 0.01, 10**6), (1.0, 0.01, 10**4), (1.0, 0.001, 10**5)]


@pytest.mark.parametrize('t0,h,N', LONG)
def test_long_runs_reach_the_end_and_not_beyond(t0, h, N):
   _spring(['Path', 1, '-dt', h * (N // 2), '-values', 1.0, 2.0, 3.0, '-startTime', t0])
   _static(h, t0)
   assert ops.analyze(N) == 0
   assert ops.nodeDisp(2, 1) == pytest.approx(3.0, rel=1e-9)
   assert ops.analyze(1) == 0
   assert ops.nodeDisp(2, 1) == 0.0
   ops.wipe()


def test_the_limit_start_86400_step_1e5_400000_steps():
   # inside the stated limit N*(t0/h) + N^2/2 < 1/eps: 3.46e15 < 4.50e15
   t0, h, N = 86400.0, 1e-5, 400000
   assert N * (t0 / h) + N * N / 2.0 < 2.0 ** 52
   _spring(['Path', 1, '-dt', h * (N // 2), '-values', 1.0, 2.0, 3.0, '-startTime', t0])
   _static(h, t0)
   assert ops.analyze(N) == 0
   assert ops.nodeDisp(2, 1) == pytest.approx(3.0, rel=1e-9)
   assert ops.analyze(1) == 0
   assert ops.nodeDisp(2, 1) == 0.0
   ops.wipe()


# windows: (step, step at the start, step at the end), from time 0
WINDOWS = [(0.1, 7, 13), (0.1, 10, 30), (0.01, 10, 30), (0.01, 29, 61), (0.003, 7, 13),
           (0.007, 7, 13), (0.0125, 10, 30), (0.3, 10, 30), (0.3, 29, 61), (1.1, 7, 13), (1.1, 29, 61)]


def _window_history(series_args, h, ke):
   _spring(series_args)
   _static(h)
   out = [0.0]
   for k in range(1, ke + 2):
      assert ops.analyze(1) == 0
      out.append(ops.nodeDisp(2, 1))
   ops.wipe()
   return out


@pytest.mark.parametrize('h,ks,ke', WINDOWS)
def test_rectangular_window_first_and_last_steps_are_in_it(h, ks, ke):
   f = _window_history(['Rectangular', 1, ks * h, ke * h], h, ke)
   assert (f[ks - 1], f[ks], f[ke], f[ke + 1]) == (0.0, 1.0, 1.0, 0.0)


@pytest.mark.parametrize('h,ks,ke', WINDOWS)
def test_trig_window_first_and_last_steps_are_in_it(h, ks, ke):
   # a cosine over one period: 1 at both ends of the window
   f = _window_history(['Trig', 1, ks * h, ke * h, (ke - ks) * h, '-shift', math.pi / 2.0], h, ke)
   assert f[ks - 1] == 0.0 and f[ke + 1] == 0.0
   assert f[ks] == pytest.approx(1.0, abs=1e-9) and f[ke] == pytest.approx(1.0, abs=1e-9)


@pytest.mark.parametrize('h,ks,ke', WINDOWS)
def test_triangle_window_last_step_is_in_it(h, ks, ke):
   # 1.25 periods: the end of the window is a peak
   f = _window_history(['Triangle', 1, ks * h, ke * h, (ke - ks) * h / 1.25], h, ke)
   assert f[ke] == pytest.approx(1.0, abs=1e-9) and f[ke + 1] == 0.0


def _mpacc(t, period, gamma, nu, a):
   # the Mavroeidis and Papageorgiou pulse acceleration MPAccSeries returns
   pi = math.pi
   phase = 2.0 * pi * t / period - pi * gamma + nu * pi / 180.0
   part2 = gamma * math.sin(phase) * (1.0 - math.cos(2.0 * pi * t / (period * gamma)))
   return (a * pi) / (period * gamma) * (math.sin(2.0 * pi * t / (period * gamma)) * math.cos(phase) - part2)


@pytest.mark.parametrize('h,ks,ke', WINDOWS)
def test_mpacc_window_first_and_last_steps_are_in_it(h, ks, ke):
   # every step against the closed form at the time the steps add up to
   period, gamma, nu, a = (ke - ks) * h, 2.0, 30.0, 1.5
   f = _window_history(['MPAcc', 1, ks * h, ke * h, period, '-gammaMP', gamma, '-nuMP', nu, '-AFactor', a], h, ke)
   t = 0.0
   for k in range(1, ke + 2):
      t += h
      expected = _mpacc(t, period, gamma, nu, a) if ks <= k <= ke else 0.0
      assert f[k] == pytest.approx(expected, rel=1e-9, abs=1e-12), (k, t)


INTEGRATORS = [('Newmark', 0.5, 0.25), ('HHT', 0.7), ('HHT', 2.0 / 3.0),
               ('GeneralizedAlpha', 0.9, 0.8), ('CentralDifference',)]


@pytest.mark.parametrize('integrator', INTEGRATORS, ids=lambda i: ' '.join(str(x) for x in i))
def test_transient_integrators_reach_the_end(integrator):
   dt, n = 0.3, 101
   vals = [float(i + 1) for i in range(n)]
   _spring(['Path', 1, '-dt', dt, '-values', *vals])
   ops.mass(2, 1.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormUnbalance', 1e-10, 10); ops.algorithm('Linear'); ops.integrator(*integrator)
   ops.analysis('Transient')
   assert ops.analyze(n - 1, dt) == 0
   t = ops.getTime()
   # the factor at the domain's own final time: a static step of 0
   ops.wipeAnalysis()
   _static(0.0)
   assert ops.analyze(1) == 0 and ops.getTime() == t
   assert ops.getLoadFactor(1) == pytest.approx(vals[-1], rel=1e-9)
   ops.wipe()


def test_load_const_freezes_the_last_value():
   dt, n = 0.3, 101
   vals = [float(i + 1) for i in range(n)]
   _spring(['Path', 1, '-dt', dt, '-values', *vals])
   _static(dt)
   assert ops.analyze(n - 1) == 0
   ops.loadConst('-time', 0.0)
   assert ops.analyze(1) == 0
   assert ops.nodeDisp(2, 1) == pytest.approx(vals[-1], rel=1e-9)
   ops.wipe()


CHILD = r'''
import json, sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
mode, folder = sys.argv[1], sys.argv[2]
dt, n = 0.3, 101
vals = [float(i + 1) for i in range(n)]
def model():
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1)
   ops.uniaxialMaterial('Elastic', 1, 1.0)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.timeSeries('Path', 1, '-dt', dt, '-values', *vals); ops.pattern('Plain', 1, 1); ops.load(2, 1.0)
def analysis():
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormUnbalance', 1e-12, 5); ops.algorithm('Linear'); ops.integrator('LoadControl', dt)
   ops.analysis('Static')
if mode == 'save':
   model(); analysis()
   assert ops.analyze(90) == 0
   ops.database('File', folder + '/db'); ops.save(1)
   out = [ops.getTime()]
else:
   model(); ops.database('File', folder + '/db'); ops.restore(1); analysis()
   out = [ops.getTime()]
   assert ops.analyze(10) == 0
   out.append(ops.nodeDisp(2, 1))
print('OUT', json.dumps(out), flush=True)
'''


def _run(mode, folder):
   p = subprocess.run([sys.executable, '-c', CHILD, mode, folder], capture_output=True, text=True, timeout=120)
   lines = [l for l in p.stdout.splitlines() if l.startswith('OUT')]
   assert lines, (mode, p.returncode, p.stdout[-300:], p.stderr[-300:])
   return json.loads(lines[0][4:]), p.stderr


def test_a_restored_analysis_keeps_the_bound_and_reaches_the_end(tmp_path):
   # saved after 90 of 100 steps; the 10 steps after the restore reach the
   # end only if the bound of the first 90 is restored with the time
   (t_saved,), _ = _run('save', str(tmp_path))
   (t_restored, at_end), err = _run('restore', str(tmp_path))
   assert t_restored == t_saved
   assert at_end == pytest.approx(101.0, rel=1e-9)
   assert 'no bound on the rounding' not in err
