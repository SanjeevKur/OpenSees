import math
from fractions import Fraction

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# The time of an analysis is a sum of rounded steps, so the step meant for the
# last point of a series, or for the start or the end of its window, lands a
# few roundings beside it. The series compared the times exactly: when the sum
# fell just past the end, the last value was lost (0 instead of it). They now
# take a time that is beside the first or the last point by no more than
# rounding to be at it (TimeSeries::atEnds): 1e-10 of the time, the most that a
# million additions gather, and never more than 1e-5 of the series' interval.
#
# The checks (a spring k = 1 under a load of 1: the displacement is the
# factor): the step that reaches the end gives the last value, which is not 0,
# and the step after it gives 0. The pulses are compared with exact fractions.


def _spring(series_args):
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1); ops.mass(2, 1.0)
   ops.uniaxialMaterial('Elastic', 1, 1.0)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.timeSeries(*series_args)


def _load():
   ops.pattern('Plain', 1, 1); ops.load(2, 1.0)


def _static(h):
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormUnbalance', 1e-12, 5); ops.algorithm('Linear'); ops.integrator('LoadControl', h)
   ops.analysis('Static')


def _transient(*integrator):
   ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormUnbalance', 1e-10, 10); ops.algorithm('Linear'); ops.integrator(*integrator)
   ops.analysis('Transient')


def _factor_at(t):
   # what the series gives at the domain time t: a static step of 0
   ops.setTime(t)
   assert ops.analyze(1) == 0
   return ops.nodeDisp(2, 1)


DTS = [0.1, 0.01, 0.02, 0.005, 0.001, 0.003, 0.007, 0.0125, 0.05, 0.3, 0.7, 1.1]
STARTS = [0.0, 0.1, 10.0]


def _summed(t0, h, n):
   t = t0
   for _ in range(n):
      t += h
   return t


@pytest.mark.parametrize('dt', DTS)
def test_540_paths_end_with_their_last_value(dt):
   # up to 280,000 steps: the times are summed here as the domain sums them
   wrong = []
   for n in (3, 11, 101, 2001, 40001):
      for t0 in STARTS:
         _spring(['Path', 1, '-dt', dt, '-values', *[float(i + 1) for i in range(n)], '-startTime', t0])
         _load(); _static(0.0)
         for m in (1, 3, 7):
            end = _summed(t0, dt / m, (n - 1) * m)
            got = _factor_at(end), _factor_at(end + dt / m)
            if abs(got[0] - n) > 1e-9 * n or got[1] != 0.0:
               wrong.append((n, m, t0, got))
   ops.wipe()
   assert not wrong, '%d of 45, e.g. %s' % (len(wrong), wrong[:3])


def test_paths_that_end_at_time_0():
   # the times before were larger than the last one, and so was their rounding
   wrong = []
   for dt in DTS:
      for n in (3, 11, 101):
         t0 = -(n - 1) * dt
         _spring(['Path', 1, '-dt', dt, '-values', *[float(i + 1) for i in range(n)], '-startTime', t0])
         _load(); _static(0.0)
         for m in (1, 3, 7):
            end = _summed(t0, dt / m, (n - 1) * m)
            got = _factor_at(end), _factor_at(end + dt / m)
            if abs(got[0] - n) > 1e-9 * n or got[1] != 0.0:
               wrong.append((dt, n, m, got))
   ops.wipe()
   assert not wrong, '%d of 108, e.g. %s' % (len(wrong), wrong[:3])


# start, step, number of steps, interval of the path (3 points, or 2 if one step)
LONG = [(1000.0, 0.01, 10**6, 5000.0), (1000.0, 0.007, 10**5, 350.0), (1.0, 0.01, 10**6, 5000.0),
        (1.0, 0.001, 10**5, 50.0), (86400.0, 1e-5, 400000, 2.0), (0.0, 0.005, 200000, 1000.0),
        (1.7e9, 0.001, 1000, 0.5), (1.7e9, 0.01, 2000, 10.0)]


@pytest.mark.parametrize('t0,h,n,dt', LONG)
def test_long_runs_reach_the_end_and_not_beyond(t0, h, n, dt):
   points = round(n * h / dt) + 1
   _spring(['Path', 1, '-dt', dt, '-values', *[float(i + 1) for i in range(points)], '-startTime', t0])
   _load(); _static(0.0)
   end = _summed(t0, h, n)
   got = _factor_at(end), _factor_at(end + h)
   ops.wipe()
   # at 1.7e9 s a step of 0.001 s is itself rounded: within one step of the end
   assert got == (pytest.approx(points, abs=h / dt), 0.0)


@pytest.mark.parametrize('form', ['-dt', '-time'])
@pytest.mark.parametrize('use_last', [False, True])
def test_the_end_reached_by_the_analysis_itself(form, use_last):
   n, wrong = 101, []
   vals = [float(i + 1) for i in range(n)]
   for dt in DTS:
      for t0 in STARTS:
         for m in (1, 3):
            args = ['Path', 1, '-dt', dt, '-values', *vals, '-startTime', t0] if form == '-dt' else \
                   ['Path', 1, '-time', *[t0 + i * dt for i in range(n)], '-values', *vals]
            if use_last and form == '-dt':   # -time does not read -useLast
               args.append('-useLast')
            _spring(args); _load(); _static(dt / m); ops.setTime(t0)
            assert ops.analyze((n - 1) * m) == 0
            at_end = ops.nodeDisp(2, 1)
            assert ops.analyze(1) == 0
            after = n if use_last and form == '-dt' else 0.0
            if abs(at_end - n) > 1e-9 * n or ops.nodeDisp(2, 1) != after:
               wrong.append((dt, t0, m, at_end, ops.nodeDisp(2, 1)))
   ops.wipe()
   assert not wrong, '%d of 72, e.g. %s' % (len(wrong), wrong[:3])


# windows: (step, step at the start, step at the end), from time 0
WINDOWS = [(0.1, 7, 13), (0.1, 10, 30), (0.01, 10, 30), (0.01, 29, 61), (0.003, 7, 13), (0.007, 7, 13),
           (0.0125, 10, 30), (0.3, 10, 30), (0.3, 29, 61), (1.1, 7, 13), (1.1, 29, 61)]


def _mpacc(t, period, gamma, nu, a):
   # the pulse of Mavroeidis and Papageorgiou that MPAccSeries returns
   pi = math.pi
   phase = 2.0 * pi * t / period - pi * gamma + nu * pi / 180.0
   part2 = gamma * math.sin(phase) * (1.0 - math.cos(2.0 * pi * t / (period * gamma)))
   return (a * pi) / (period * gamma) * (math.sin(2.0 * pi * t / (period * gamma)) * math.cos(phase) - part2)


@pytest.mark.parametrize('kind', ['Rectangular', 'Trig', 'Triangle', 'MPAcc'])
def test_the_first_and_the_last_step_of_a_window_are_in_it(kind):
   wrong = []
   for h, ks, ke in WINDOWS:
      a, b, span = ks * h, ke * h, (ke - ks) * h
      args, first, last = {
         'Rectangular': (['Rectangular', 1, a, b], 1.0, 1.0),
         # a cosine over one period: 1 at both ends
         'Trig': (['Trig', 1, a, b, span, '-shift', math.pi / 2.0], 1.0, 1.0),
         # one period and a quarter: 0 at the start, the peak at the end
         'Triangle': (['Triangle', 1, a, b, span / 1.25], 0.0, 1.0),
         'MPAcc': (['MPAcc', 1, a, b, span, '-gammaMP', 2.0, '-nuMP', 30.0, '-AFactor', 1.5],
                   _mpacc(a, span, 2.0, 30.0, 1.5), _mpacc(b, span, 2.0, 30.0, 1.5))}[kind]
      _spring(args); _load(); _static(h)
      f = [0.0]
      for k in range(ke + 1):
         assert ops.analyze(1) == 0
         f.append(ops.nodeDisp(2, 1))
      got = f[ks - 1], f[ks], f[ke], f[ke + 1]
      if got != (0.0, pytest.approx(first, abs=1e-9), pytest.approx(last, abs=1e-9), 0.0):
         wrong.append((h, ks, ke, got))
   ops.wipe()
   assert not wrong, wrong


PULSES = [('0.1', '0.5', Fraction(2, 5)), ('0.1', '0.7', Fraction(3, 7)), ('0.01', '0.1', Fraction(3, 10)),
          ('0.05', '0.3', Fraction(1, 2)), ('0.1', '0.3', Fraction(2, 3)), ('0.02', '0.14', Fraction(2, 7)),
          ('0.1', '1.0', Fraction(3, 10)), ('0.03', '0.09', Fraction(1, 3))]


@pytest.mark.parametrize('h,period,width', PULSES, ids=['h%s-P%s-w%s' % (h, p, w) for h, p, w in PULSES])
def test_the_edges_of_the_pulses(h, period, width):
   # on at the start of a period, off at the end of the width
   _spring(['Pulse', 1, 0.0, 1000.0, float(period), '-width', float(width)]); _load(); _static(float(h))
   wrong = []
   for n in range(1, 400):
      assert ops.analyze(1) == 0
      expected = 1.0 if (n * Fraction(h) / Fraction(period)) % 1 < width else 0.0
      if ops.nodeDisp(2, 1) != expected:
         wrong.append((n, ops.getTime(), ops.nodeDisp(2, 1), expected))
   ops.wipe()
   assert not wrong, '%d of 399 steps, e.g. %s' % (len(wrong), wrong[:3])


# a record of 101 values at 0.3 s, which every transient run below lost
DT, N = 0.3, 101
VALS = [float(i + 1) for i in range(N)]
RECORD = ['Path', 1, '-dt', DT, '-values', *VALS]


@pytest.mark.parametrize('integrator', [('Newmark', 0.5, 0.25), ('HHT', 0.7), ('GeneralizedAlpha', 0.9, 0.8),
                                        ('CentralDifference',)], ids=lambda i: i[0])
def test_transient_runs_reach_the_end(integrator):
   _spring(RECORD); _load(); _transient(*integrator)
   assert ops.analyze(N - 1, DT) == 0
   # HHT and others apply the load inside the step: ask at the final time
   ops.wipeAnalysis(); _static(0.0)
   assert ops.analyze(1) == 0
   assert ops.getLoadFactor(1) == pytest.approx(VALS[-1], rel=1e-9)
   ops.wipe()


def test_load_const_keeps_the_last_value():
   _spring(RECORD); _load(); _static(DT)
   assert ops.analyze(N - 1) == 0
   ops.loadConst('-time', 0.0)
   assert ops.analyze(1) == 0
   assert ops.nodeDisp(2, 1) == pytest.approx(VALS[-1], rel=1e-9)
   ops.wipe()


def test_ground_acceleration_and_the_recorded_total_acceleration(tmp_path):
   out = tmp_path / 'acc.txt'
   _spring(RECORD)
   ops.pattern('UniformExcitation', 1, 1, '-accel', 1)
   ops.recorder('Node', '-file', str(out), '-precision', 16, '-timeSeries', 1, '-node', 2, '-dof', 1, 'accel')
   _transient('Newmark', 0.5, 0.25)
   assert ops.analyze(N - 1, DT) == 0
   assert ops.getLoadFactor(1) == pytest.approx(VALS[-1], rel=1e-9)
   relative = ops.nodeAccel(2, 1)
   assert ops.analyze(1, DT) == 0
   assert ops.getLoadFactor(1) == 0.0
   ops.wipe()
   assert float(out.read_text().split()[-2]) == pytest.approx(relative + VALS[-1], rel=1e-9)


def test_an_imposed_ground_displacement():
   _spring(RECORD)
   ops.node(3, 0.0); ops.mass(3, 1.0)
   ops.element('zeroLength', 2, 2, 3, '-mat', 1, '-dir', 1)
   ops.pattern('MultipleSupport', 1)
   ops.groundMotion(1, 'Plain', '-disp', 1)
   ops.imposedMotion(1, 1, 1)
   _transient('Newmark', 0.5, 0.25)
   assert ops.analyze(N - 1, DT) == 0
   assert ops.nodeDisp(1, 1) == pytest.approx(VALS[-1], rel=1e-9)
   assert ops.analyze(1, DT) == 0
   assert ops.nodeDisp(1, 1) == 0.0
   ops.wipe()


def test_the_sensitivity_to_the_factor_of_a_record():
   # the load is linear in the factor F: du/dF = u/F at every step
   F = 2.0
   _spring(RECORD + ['-factor', F]); _load()
   ops.parameter(1, 'loadPattern', 1, 'timeSeries', 'factor')
   _transient('Newmark', 0.5, 0.25)
   ops.algorithm('Newton'); ops.sensitivityAlgorithm('-computeAtEachStep')
   wrong = []
   for k in range(1, N + 1):
      assert ops.analyze(1, DT) == 0
      u, s = ops.nodeDisp(2, 1), ops.sensNodeDisp(2, 1, 1)
      if abs(s - u / F) > 1e-10 * max(1.0, abs(u / F)):
         wrong.append((k, u / F, s))
      if k == N - 1:
         assert ops.getLoadFactor(1) == pytest.approx(F * VALS[-1], rel=1e-12)
   ops.wipe()
   assert not wrong, wrong[:3]
