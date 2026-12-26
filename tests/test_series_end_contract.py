import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# Every time series with an end keeps one rule: its last point is at
# getStartTime() + getDuration(). sdfResponse and the ground-motion
# integrators rely on it. RampSeries returned tStart + tRamp as its duration
# while its start is tStart, so its "last point" was at 2*tStart + tRamp: an
# sdfResponse of a ramp from 2 to 3 s ran on to 5 s. It returns tRamp now.
#
# The check, for each series with an end, from 2 to 3 s: its values at
# every 1/128 s from 2 to 3 (read through a static step of 0 at each time)
# make a Path series from 2 to 3; sdfResponse of the series and of that Path
# must agree, which they do only if the series ends where its last point is.
# MPAccSeries had no getStartTime of its own (0), so its last point was at
# tFinish - tStart; it returns tStart now.

# a step of 2**-7 s: every sum of steps from 2 is exact, so the series is
# read at the same times by the static steps and by sdfResponse
H = 2.0 ** -7
SERIES = {
   'Rectangular': ['Rectangular', 1, 2.0, 3.0],
   'Trig': ['Trig', 1, 2.0, 3.0, 0.7],
   'Triangle': ['Triangle', 1, 2.0, 3.0, 0.4],
   'Pulse': ['Pulse', 1, 2.0, 3.0, 0.3, '-width', 0.4],
   'Ramp': ['Ramp', 1, 2.0, 1.0],
   'MPAcc': ['MPAcc', 1, 2.0, 3.0, 1.0, '-gammaMP', 2.0, '-nuMP', 30.0],
   'Path -dt': ['Path', 1, '-dt', 0.25, '-values', 0.0, 1.0, -0.5, 0.75, 0.25, '-startTime', 2.0],
   'Path -time': ['Path', 1, '-time', 2.0, 2.3, 2.6, 3.0, '-values', 0.0, 1.0, -1.0, 0.5],
}


def _values(args):
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1)
   ops.uniaxialMaterial('Elastic', 1, 1.0)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.timeSeries(*args); ops.pattern('Plain', 1, 1); ops.load(2, 1.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormUnbalance', 1e-12, 5); ops.algorithm('Linear'); ops.integrator('LoadControl', 0.0)
   ops.analysis('Static')
   out = []
   for k in range(129):
      ops.setTime(2.0 + k * H)
      assert ops.analyze(1) == 0
      out.append(ops.getLoadFactor(1))
   ops.wipe()
   return out


@pytest.mark.parametrize('name', sorted(SERIES))
def test_the_last_point_is_at_start_plus_duration(name):
   samples = _values(SERIES[name])
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.timeSeries(*SERIES[name])
   ops.timeSeries('Path', 2, '-dt', H, '-values', *samples, '-startTime', 2.0)
   series = ops.sdfResponse(1.0, 0.05, 40.0, 1.0e6, 0.0, 1, H)
   path = ops.sdfResponse(1.0, 0.05, 40.0, 1.0e6, 0.0, 2, H)
   ops.wipe()
   assert path[0] > 0.0
   for i in (0, 1, 3, 4):   # umax, u at the end, amax, its time
      assert series[i] == pytest.approx(path[i], rel=1e-9, abs=1e-12), (name, i, series, path)
