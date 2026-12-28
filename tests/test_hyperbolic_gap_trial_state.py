try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# HyperbolicGapMaterial kept the history of trials that were tried and
# abandoned: setTrialStrain moved TstrainMin (the deepest strain on the
# compression envelope) and the onset-of-unloading/reloading points without
# first setting them back to their committed values, and a trial at the
# committed strain off the envelope kept the previous trial's stress and
# tangent. A Newton iteration that overshot into deeper compression therefore
# moved the envelope point for good: a committed cyclic path differed by more
# than the peak stress when rejected trials were made before each step.
#
# The checks:
# - a committed cyclic strain path gives the same stress and tangent at every
#   step with and without rejected trials before each step (far in
#   compression, far in tension, back at the committed strain);
# - monotonic compression follows the hyperbolic envelope
#   sigma = (e - gap) / (1/Kmax + Rf (e - gap) / Fult) beyond the gap, zero
#   before it.

PARAMETERS = [
   (2.0e3, 2.0e3, 0.7, -50.0, -0.01),
   (2.0e4, 1.0e4, 0.9, -100.0, -0.002),
]


def _path(amp, n=12):
   pts = []
   for a in (0.3, -0.6, 1.0, -1.0, 0.5, 1.4, -1.4, 0.2):
      start = pts[-1] if pts else 0.0
      pts += [start + (a * amp - start) * i / n for i in range(1, n + 1)]
   return pts


def _material_path(params, strains, rejected=None):
   ops.wipe()
   ops.uniaxialMaterial('HyperbolicGapMaterial', 1, *params)
   ops.testUniaxialMaterial(1)
   out, committed = [], 0.0
   for e in strains:
      if rejected is not None:
         for r in (-rejected, rejected, committed):
            ops.setTrialStrain(r)
      ops.setStrain(e)   # the converged trial and its commit
      out.append((ops.getStress(), ops.getTangent()))
      committed = e
   ops.wipe()
   return out


@pytest.mark.parametrize('params', PARAMETERS, ids=['soft', 'stiff'])
def test_rejected_trials_leave_no_trace(params):
   amp = 0.05 if params[4] < -0.005 else 0.02
   strains = _path(amp)
   plain = _material_path(params, strains)
   tried = _material_path(params, strains, rejected=3.0 * amp)
   scale = max(abs(s) for s, _ in plain)
   tscale = max(abs(t) for _, t in plain)
   for step, ((s0, t0), (s1, t1)) in enumerate(zip(plain, tried)):
      assert abs(s1 - s0) <= 1e-12 * scale, (step, s0, s1)
      assert abs(t1 - t0) <= 1e-12 * tscale, (step, t0, t1)


@pytest.mark.parametrize('params', PARAMETERS, ids=['soft', 'stiff'])
def test_monotonic_compression_follows_the_envelope(params):
   kmax, kur, rf, fult, gap = params
   strains = [gap * f for f in (0.5, 1.0, 1.5, 3.0, 6.0, 12.0)]
   out = _material_path(params, strains)
   for e, (s, t) in zip(strains, out):
      expected = 0.0 if e >= gap else (e - gap) / (1.0 / kmax + rf * (e - gap) / fult)
      assert s == pytest.approx(expected, rel=1e-12, abs=1e-12 * abs(fult)), (e, s, expected)
