import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# A Path series given with -dt treated its own last point as outside
# (`incr2 >= size` returned 0 at the last point itself), while the same
# history given with -time, every windowed series and the documented
# interpolation include it: one history, two answers, depending on how it was
# typed. The last point now belongs to the series; only a time after it is
# outside (0, or the last value with -useLast). The same test is changed in
# PeerMotion and PeerNGAMotion (which read their records over the internet,
# so they are not tested here).
#
# The check: a spring k = 1 under a load of 1 scaled by the series, one static
# step to an exactly representable time; the displacement is the factor.


def _factor_at(series_args, t):
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1)
   ops.uniaxialMaterial('Elastic', 1, 1.0)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.timeSeries('Path', 1, *series_args)
   ops.pattern('Plain', 1, 1); ops.load(2, 1.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormUnbalance', 1e-12, 5); ops.algorithm('Linear'); ops.integrator('LoadControl', t)
   ops.analysis('Static')
   assert ops.analyze(1) == 0
   u = ops.nodeDisp(2, 1)
   ops.wipe()
   return u


CASES = [
   # (series arguments, time, expected factor)
   (['-dt', 1.0, '-values', 0.0, 2.0], 1.0, 2.0),                       # at the last point
   (['-dt', 0.25, '-values', 0.0, 1.0, 3.0], 0.5, 3.0),                 # at the last point, another spacing
   (['-dt', 1.0, '-values', 0.0, 2.0, '-startTime', 2.0], 3.0, 2.0),    # with a start time
   (['-dt', 1.0, '-values', 0.0, 2.0, '-prependZero'], 2.0, 2.0),      # with a prepended zero
   (['-dt', 1.0, '-values', 0.0, 2.0, '-factor', 3.0], 1.0, 6.0),      # with a factor
   (['-time', 0.0, 1.0, '-values', 0.0, 2.0], 1.0, 2.0),               # the -time form, as before
   (['-dt', 1.0, '-values', 0.0, 2.0], 0.5, 1.0),                       # inside: unchanged
   (['-dt', 1.0, '-values', 0.0, 2.0], 1.5, 0.0),                       # after the end: 0, unchanged
   (['-dt', 1.0, '-values', 0.0, 2.0, '-useLast'], 1.5, 2.0),          # after the end with -useLast
]


@pytest.mark.parametrize('args,t,expected', CASES, ids=[' '.join(str(a) for a in c[0]) + ' t=%g' % c[1] for c in CASES])
def test_the_last_point_belongs_to_the_series(args, t, expected):
   assert _factor_at(args, t) == pytest.approx(expected, rel=1e-14, abs=1e-14)
